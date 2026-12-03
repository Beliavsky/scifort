! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_continuous_likelihood_nd_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_negative, &
        ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_likelihood
    use scifort_c_api_generated_continuous_likelihood_nd
    implicit none
    real(dp) :: data(6), values(3), expected, nan_value, inf_value
    integer(c_int) :: dims(2), shape_buffer(2), rank_out, status
    integer :: axis, keep, scenario, count, nobs, i, comparisons

    comparisons=0
    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    inf_value=ieee_value(0.0_dp,ieee_positive_inf)
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_normal_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=normal_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=normal_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=normal_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'normal_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_normal_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=normal_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=normal_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=normal_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'normal_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponential_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponential_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=exponential_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=exponential_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'exponential_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponential_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponential_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=exponential_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=exponential_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'exponential_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_logistic_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=logistic_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=logistic_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=logistic_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'logistic_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_logistic_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=logistic_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=logistic_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=logistic_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'logistic_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_laplace_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=laplace_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=laplace_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=laplace_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'laplace_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_laplace_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=laplace_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=laplace_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=laplace_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'laplace_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_cauchy_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=cauchy_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=cauchy_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=cauchy_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'cauchy_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_cauchy_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=cauchy_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=cauchy_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=cauchy_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'cauchy_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rayleigh_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rayleigh_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=rayleigh_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=rayleigh_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'rayleigh_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rayleigh_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rayleigh_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=rayleigh_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=rayleigh_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'rayleigh_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halfnorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halfnorm_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=halfnorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=halfnorm_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'halfnorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halfnorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halfnorm_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=halfnorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=halfnorm_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'halfnorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halfcauchy_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halfcauchy_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=halfcauchy_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=halfcauchy_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'halfcauchy_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halfcauchy_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halfcauchy_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=halfcauchy_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=halfcauchy_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'halfcauchy_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halflogistic_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halflogistic_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=halflogistic_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=halflogistic_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'halflogistic_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halflogistic_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halflogistic_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=halflogistic_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=halflogistic_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'halflogistic_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gumbel_r_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gumbel_r_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=gumbel_r_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=gumbel_r_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'gumbel_r_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gumbel_r_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gumbel_r_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=gumbel_r_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=gumbel_r_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'gumbel_r_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gumbel_l_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gumbel_l_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=gumbel_l_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=gumbel_l_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'gumbel_l_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gumbel_l_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gumbel_l_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=gumbel_l_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=gumbel_l_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'gumbel_l_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_uniform_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=uniform_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=uniform_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=uniform_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'uniform_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_uniform_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=uniform_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=uniform_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=uniform_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'uniform_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[1.5_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_weibull_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=weibull_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=weibull_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=weibull_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'weibull_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[1.5_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_weibull_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=weibull_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=weibull_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=weibull_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'weibull_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_lognormal_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=lognormal_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=lognormal_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=lognormal_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'lognormal_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_lognormal_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=lognormal_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=lognormal_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=lognormal_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'lognormal_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gamma_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gamma_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=gamma_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=gamma_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'gamma_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gamma_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gamma_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=gamma_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=gamma_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'gamma_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_beta_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=beta_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=beta_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=beta_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'beta_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_beta_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=beta_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=beta_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=beta_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'beta_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_invgamma_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=invgamma_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=invgamma_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=invgamma_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'invgamma_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_invgamma_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=invgamma_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=invgamma_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=invgamma_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'invgamma_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betaprime_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betaprime_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=betaprime_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=betaprime_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'betaprime_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betaprime_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betaprime_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=betaprime_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=betaprime_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'betaprime_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[1.5_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_burr_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=burr_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=burr_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=burr_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'burr_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[1.5_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_burr_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=burr_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=burr_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=burr_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'burr_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[1.5_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_burr12_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=burr12_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=burr12_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=burr12_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'burr12_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[1.5_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_burr12_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=burr12_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=burr12_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=burr12_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'burr12_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_chi2_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=chi2_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=chi2_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=chi2_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'chi2_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_chi2_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=chi2_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=chi2_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=chi2_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'chi2_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_t_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=t_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=t_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=t_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'t_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_t_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=t_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=t_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=t_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'t_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,-1.0_dp,0.5_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_pareto_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=pareto_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=pareto_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=pareto_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'pareto_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,-1.0_dp,0.5_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_pareto_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=pareto_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=pareto_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=pareto_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'pareto_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_f_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=f_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=f_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=f_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'f_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_f_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=f_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=f_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=f_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'f_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_powerlaw_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=powerlaw_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=powerlaw_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=powerlaw_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'powerlaw_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_powerlaw_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=powerlaw_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=powerlaw_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=powerlaw_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'powerlaw_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.4_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_triang_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=triang_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=triang_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=triang_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'triang_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.4_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_triang_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=triang_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=triang_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=triang_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'triang_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genpareto_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genpareto_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genpareto_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genpareto_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genpareto_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genpareto_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genpareto_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genpareto_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genpareto_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genpareto_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_arcsine_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=arcsine_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=arcsine_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=arcsine_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'arcsine_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_arcsine_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=arcsine_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=arcsine_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=arcsine_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'arcsine_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_lomax_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=lomax_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=lomax_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=lomax_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'lomax_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_lomax_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=lomax_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=lomax_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=lomax_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'lomax_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_chi_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=chi_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=chi_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=chi_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'chi_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_chi_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=chi_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=chi_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=chi_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'chi_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_maxwell_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=maxwell_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=maxwell_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=maxwell_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'maxwell_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_maxwell_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=maxwell_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=maxwell_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=maxwell_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'maxwell_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_cosine_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=cosine_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=cosine_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=cosine_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'cosine_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_cosine_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=cosine_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=cosine_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=cosine_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'cosine_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_semicircular_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=semicircular_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=semicircular_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=semicircular_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'semicircular_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_semicircular_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=semicircular_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=semicircular_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=semicircular_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'semicircular_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,2.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_anglit_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=anglit_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=anglit_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=anglit_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'anglit_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,2.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_anglit_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=anglit_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=anglit_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=anglit_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'anglit_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_moyal_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=moyal_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=moyal_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=moyal_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'moyal_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_moyal_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=moyal_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=moyal_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=moyal_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'moyal_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_hypsecant_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=hypsecant_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=hypsecant_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=hypsecant_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'hypsecant_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_hypsecant_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=hypsecant_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=hypsecant_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=hypsecant_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'hypsecant_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_invgauss_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=invgauss_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=invgauss_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=invgauss_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'invgauss_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_invgauss_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=invgauss_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=invgauss_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=invgauss_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'invgauss_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_levy_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=levy_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=levy_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=levy_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'levy_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_levy_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=levy_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=levy_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=levy_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'levy_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_loglaplace_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=loglaplace_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=loglaplace_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=loglaplace_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'loglaplace_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_loglaplace_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=loglaplace_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=loglaplace_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=loglaplace_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'loglaplace_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_bradford_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=bradford_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=bradford_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=bradford_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'bradford_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_bradford_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=bradford_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=bradford_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=bradford_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'bradford_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncexpon_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncexpon_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=truncexpon_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=truncexpon_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'truncexpon_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncexpon_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncexpon_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=truncexpon_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=truncexpon_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'truncexpon_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_fisk_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=fisk_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=fisk_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=fisk_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'fisk_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_fisk_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=fisk_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=fisk_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=fisk_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'fisk_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dweibull_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dweibull_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=dweibull_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=dweibull_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'dweibull_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dweibull_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dweibull_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=dweibull_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=dweibull_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'dweibull_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_alpha_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=alpha_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=alpha_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=alpha_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'alpha_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_alpha_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=alpha_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=alpha_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=alpha_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'alpha_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_fatiguelife_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=fatiguelife_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=fatiguelife_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=fatiguelife_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'fatiguelife_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_fatiguelife_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=fatiguelife_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=fatiguelife_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=fatiguelife_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'fatiguelife_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genlogistic_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genlogistic_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genlogistic_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genlogistic_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genlogistic_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genlogistic_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genlogistic_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genlogistic_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genlogistic_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genlogistic_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gennorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gennorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=gennorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=gennorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'gennorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gennorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gennorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=gennorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=gennorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'gennorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nakagami_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nakagami_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=nakagami_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=nakagami_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'nakagami_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nakagami_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nakagami_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=nakagami_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=nakagami_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'nakagami_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_powernorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=powernorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=powernorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=powernorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'powernorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_powernorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=powernorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=powernorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=powernorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'powernorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_loggamma_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=loggamma_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=loggamma_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=loggamma_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'loggamma_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_loggamma_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=loggamma_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=loggamma_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=loggamma_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'loggamma_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_wald_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=wald_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=wald_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=wald_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'wald_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_wald_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=wald_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=wald_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=wald_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'wald_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gompertz_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gompertz_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=gompertz_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=gompertz_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'gompertz_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gompertz_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gompertz_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=gompertz_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=gompertz_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'gompertz_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_invweibull_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=invweibull_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=invweibull_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=invweibull_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'invweibull_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_invweibull_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=invweibull_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=invweibull_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=invweibull_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'invweibull_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.5_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genhalflogistic_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genhalflogistic_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genhalflogistic_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genhalflogistic_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genhalflogistic_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.5_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genhalflogistic_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genhalflogistic_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genhalflogistic_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genhalflogistic_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genhalflogistic_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponpow_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponpow_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=exponpow_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=exponpow_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'exponpow_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponpow_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponpow_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=exponpow_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=exponpow_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'exponpow_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponweib_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponweib_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=exponweib_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=exponweib_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'exponweib_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponweib_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponweib_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=exponweib_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=exponweib_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'exponweib_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_powerlognorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=powerlognorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=powerlognorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=powerlognorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'powerlognorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_powerlognorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=powerlognorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=powerlognorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=powerlognorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'powerlognorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[1.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_levy_l_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=levy_l_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=levy_l_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=levy_l_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'levy_l_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[1.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_levy_l_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=levy_l_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=levy_l_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=levy_l_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'levy_l_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,1.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_weibull_max_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=weibull_max_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=weibull_max_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=weibull_max_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'weibull_max_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,1.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_weibull_max_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=weibull_max_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=weibull_max_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=weibull_max_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'weibull_max_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rdist_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rdist_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=rdist_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=rdist_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'rdist_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rdist_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rdist_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=rdist_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=rdist_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'rdist_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skewcauchy_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skewcauchy_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=skewcauchy_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=skewcauchy_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'skewcauchy_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skewcauchy_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skewcauchy_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=skewcauchy_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=skewcauchy_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'skewcauchy_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dgamma_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dgamma_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=dgamma_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=dgamma_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'dgamma_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dgamma_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dgamma_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=dgamma_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=dgamma_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'dgamma_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_laplace_asymmetric_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=laplace_asymmetric_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=laplace_asymmetric_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=laplace_asymmetric_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'laplace_asymmetric_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_laplace_asymmetric_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=laplace_asymmetric_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=laplace_asymmetric_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=laplace_asymmetric_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'laplace_asymmetric_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[-1.0_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncnorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncnorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=truncnorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=truncnorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'truncnorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[-1.0_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncnorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncnorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=truncnorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=truncnorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'truncnorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.05_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_loguniform_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=loguniform_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=loguniform_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=loguniform_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'loguniform_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.05_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_loguniform_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=loguniform_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=loguniform_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=loguniform_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'loguniform_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_foldnorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=foldnorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=foldnorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=foldnorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'foldnorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_foldnorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=foldnorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=foldnorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=foldnorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'foldnorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_foldcauchy_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=foldcauchy_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=foldcauchy_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=foldcauchy_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'foldcauchy_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_foldcauchy_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=foldcauchy_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=foldcauchy_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=foldcauchy_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'foldcauchy_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_recipinvgauss_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=recipinvgauss_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=recipinvgauss_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=recipinvgauss_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'recipinvgauss_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_recipinvgauss_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=recipinvgauss_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=recipinvgauss_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=recipinvgauss_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'recipinvgauss_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,4.0_dp,-1.0_dp,0.5_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncpareto_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncpareto_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=truncpareto_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=truncpareto_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'truncpareto_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,4.0_dp,-1.0_dp,0.5_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncpareto_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncpareto_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=truncpareto_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=truncpareto_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'truncpareto_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponnorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponnorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=exponnorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=exponnorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'exponnorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_exponnorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=exponnorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=exponnorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=exponnorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'exponnorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.3_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_johnsonsb_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=johnsonsb_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=johnsonsb_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=johnsonsb_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'johnsonsb_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.3_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_johnsonsb_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=johnsonsb_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=johnsonsb_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=johnsonsb_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'johnsonsb_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.3_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_johnsonsu_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=johnsonsu_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=johnsonsu_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=johnsonsu_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'johnsonsu_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.3_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_johnsonsu_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=johnsonsu_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=johnsonsu_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=johnsonsu_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'johnsonsu_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.2_dp,0.7_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_trapezoid_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=trapezoid_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=trapezoid_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=trapezoid_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'trapezoid_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.2_dp,0.7_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_trapezoid_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=trapezoid_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=trapezoid_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=trapezoid_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'trapezoid_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_mielke_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=mielke_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=mielke_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=mielke_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'mielke_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_mielke_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=mielke_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=mielke_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=mielke_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'mielke_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gibrat_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gibrat_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=gibrat_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=gibrat_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'gibrat_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gibrat_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gibrat_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=gibrat_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=gibrat_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'gibrat_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.4_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_wrapcauchy_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=wrapcauchy_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=wrapcauchy_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=wrapcauchy_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'wrapcauchy_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.4_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_wrapcauchy_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=wrapcauchy_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=wrapcauchy_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=wrapcauchy_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'wrapcauchy_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.2_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genextreme_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genextreme_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genextreme_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genextreme_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genextreme_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.2_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genextreme_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genextreme_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=genextreme_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=genextreme_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'genextreme_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kappa3_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kappa3_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=kappa3_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=kappa3_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'kappa3_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kappa3_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kappa3_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=kappa3_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=kappa3_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'kappa3_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.5_dp,0.2_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kappa4_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kappa4_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=kappa4_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=kappa4_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'kappa4_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.5_dp,0.2_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kappa4_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kappa4_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=kappa4_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=kappa4_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'kappa4_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncweibull_min_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncweibull_min_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=truncweibull_min_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=truncweibull_min_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'truncweibull_min_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_truncweibull_min_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=truncweibull_min_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=truncweibull_min_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=truncweibull_min_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'truncweibull_min_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gengamma_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gengamma_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=gengamma_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=gengamma_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'gengamma_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gengamma_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gengamma_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=gengamma_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=gengamma_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'gengamma_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halfgennorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halfgennorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=halfgennorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=halfgennorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'halfgennorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_halfgennorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=halfgennorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=halfgennorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=halfgennorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'halfgennorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_argus_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=argus_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=argus_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=argus_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'argus_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_argus_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=argus_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=argus_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=argus_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'argus_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_erlang_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=erlang_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=erlang_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=erlang_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'erlang_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_erlang_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=erlang_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=erlang_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=erlang_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'erlang_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_crystalball_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=crystalball_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=crystalball_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=crystalball_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'crystalball_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_crystalball_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=crystalball_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=crystalball_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=crystalball_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'crystalball_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_jf_skew_t_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=jf_skew_t_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=jf_skew_t_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=jf_skew_t_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'jf_skew_t_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_jf_skew_t_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=jf_skew_t_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=jf_skew_t_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=jf_skew_t_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'jf_skew_t_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_pearson3_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=pearson3_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=pearson3_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=pearson3_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'pearson3_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_pearson3_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=pearson3_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=pearson3_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=pearson3_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'pearson3_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rel_breitwigner_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rel_breitwigner_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=rel_breitwigner_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=rel_breitwigner_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'rel_breitwigner_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rel_breitwigner_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rel_breitwigner_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=rel_breitwigner_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=rel_breitwigner_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'rel_breitwigner_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genexpon_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genexpon_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=genexpon_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=genexpon_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'genexpon_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genexpon_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genexpon_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=genexpon_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=genexpon_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'genexpon_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skewnorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skewnorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=skewnorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=skewnorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'skewnorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skewnorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skewnorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=skewnorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=skewnorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'skewnorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.2_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_tukeylambda_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=tukeylambda_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=tukeylambda_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=tukeylambda_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'tukeylambda_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[0.2_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_tukeylambda_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=tukeylambda_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=tukeylambda_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=tukeylambda_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'tukeylambda_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rice_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rice_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=rice_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=rice_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'rice_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_rice_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=rice_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=rice_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=rice_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'rice_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(6)
        do scenario=0,4
            p=[0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(6)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dpareto_lognorm_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5), p(6),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dpareto_lognorm_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else if (axis==1) then
                            expected=dpareto_lognorm_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else
                            expected=dpareto_lognorm_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        end if
                        call check_value(values(i),expected,'dpareto_lognorm_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(6)
        do scenario=0,4
            p=[0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(6)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dpareto_lognorm_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5), p(6),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dpareto_lognorm_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else if (axis==1) then
                            expected=dpareto_lognorm_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else
                            expected=dpareto_lognorm_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        end if
                        call check_value(values(i),expected,'dpareto_lognorm_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_vonmises_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=vonmises_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=vonmises_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=vonmises_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'vonmises_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_vonmises_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=vonmises_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=vonmises_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=vonmises_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'vonmises_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_vonmises_line_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=vonmises_line_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=vonmises_line_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=vonmises_line_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'vonmises_line_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_vonmises_line_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=vonmises_line_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=vonmises_line_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=vonmises_line_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'vonmises_line_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kstwobign_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kstwobign_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=kstwobign_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=kstwobign_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'kstwobign_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kstwobign_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kstwobign_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=kstwobign_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=kstwobign_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'kstwobign_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_irwinhall_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=irwinhall_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=irwinhall_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=irwinhall_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'irwinhall_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_irwinhall_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=irwinhall_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=irwinhall_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=irwinhall_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'irwinhall_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_ksone_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=ksone_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=ksone_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=ksone_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'ksone_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_ksone_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=ksone_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=ksone_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=ksone_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'ksone_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,-0.5_dp,2.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kstwo_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kstwo_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=kstwo_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=kstwo_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'kstwo_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(3)
        do scenario=0,4
            p=[2.0_dp,-0.5_dp,2.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(3)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_kstwo_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=kstwo_nnlf(data(:nobs), &
                                p(1), p(2), p(3))
                        else if (axis==1) then
                            expected=kstwo_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3))
                        else
                            expected=kstwo_nnlf(data(i:6:2), &
                                p(1), p(2), p(3))
                        end if
                        call check_value(values(i),expected,'kstwo_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[1.5_dp,0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_levy_stable_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=levy_stable_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=levy_stable_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=levy_stable_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'levy_stable_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[1.5_dp,0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_levy_stable_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=levy_stable_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=levy_stable_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=levy_stable_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'levy_stable_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[3.0_dp,10.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_studentized_range_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=studentized_range_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=studentized_range_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=studentized_range_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'studentized_range_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[3.0_dp,10.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_studentized_range_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=studentized_range_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=studentized_range_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=studentized_range_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'studentized_range_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[3.0_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_ncx2_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=ncx2_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=ncx2_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=ncx2_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'ncx2_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[3.0_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_ncx2_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=ncx2_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=ncx2_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=ncx2_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'ncx2_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_ncf_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=ncf_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=ncf_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=ncf_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'ncf_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_ncf_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=ncf_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=ncf_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=ncf_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'ncf_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.5_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_geninvgauss_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=geninvgauss_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=geninvgauss_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=geninvgauss_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'geninvgauss_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[0.5_dp,2.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_geninvgauss_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=geninvgauss_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=geninvgauss_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=geninvgauss_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'geninvgauss_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_norminvgauss_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=norminvgauss_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=norminvgauss_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=norminvgauss_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'norminvgauss_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[2.0_dp,0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_norminvgauss_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=norminvgauss_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=norminvgauss_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=norminvgauss_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'norminvgauss_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genhyperbolic_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genhyperbolic_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=genhyperbolic_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=genhyperbolic_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'genhyperbolic_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(5)
        do scenario=0,4
            p=[0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(5)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_genhyperbolic_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=genhyperbolic_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5))
                        else if (axis==1) then
                            expected=genhyperbolic_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5))
                        else
                            expected=genhyperbolic_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5))
                        end if
                        call check_value(values(i),expected,'genhyperbolic_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[5.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nct_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nct_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=nct_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=nct_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'nct_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(4)
        do scenario=0,4
            p=[5.0_dp,1.0_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(4)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nct_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nct_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4))
                        else if (axis==1) then
                            expected=nct_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4))
                        else
                            expected=nct_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4))
                        end if
                        call check_value(values(i),expected,'nct_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(6)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(6)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gausshyper_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5), p(6),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gausshyper_loglikelihood(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else if (axis==1) then
                            expected=gausshyper_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else
                            expected=gausshyper_loglikelihood(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        end if
                        call check_value(values(i),expected,'gausshyper_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(6)
        do scenario=0,4
            p=[2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(6)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_gausshyper_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2), p(3), p(4), p(5), p(6),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=gausshyper_nnlf(data(:nobs), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else if (axis==1) then
                            expected=gausshyper_nnlf(data(2*i-1:2*i), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        else
                            expected=gausshyper_nnlf(data(i:6:2), &
                                p(1), p(2), p(3), p(4), p(5), p(6))
                        end if
                        call check_value(values(i),expected,'gausshyper_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_landau_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=landau_loglikelihood(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=landau_loglikelihood(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=landau_loglikelihood(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'landau_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: p(2)
        do scenario=0,4
            p=[0.0_dp,1.0_dp]
            data=[0.2_dp,0.4_dp,0.7_dp,0.2_dp,0.4_dp,0.7_dp]
            dims=[2,3]
            nobs=6
            if (scenario==1) data(1)=nan_value
            if (scenario==2) data(1)=inf_value
            if (scenario==3) p(2)=0.0_dp
            if (scenario==4) then
                dims(1)=0
                nobs=0
            end if
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_landau_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p(1), p(2),axis,keep,values(:count),shape_buffer,rank_out,status)
                    if (status/=0) stop 1
                    if (axis==0) then
                        if (keep==0) then
                            if (rank_out/=0 .or. any(shape_buffer/=0)) stop 2
                        else
                            if (rank_out/=2 .or. any(shape_buffer/=1)) stop 3
                        end if
                    else if (keep==1) then
                        if (rank_out/=2) stop 4
                        if (shape_buffer(axis)/=1) stop 5
                        if (shape_buffer(3-axis)/=dims(3-axis)) stop 6
                    else
                        if (rank_out/=1) stop 7
                        if (shape_buffer(1)/=dims(3-axis) .or. shape_buffer(2)/=0) stop 8
                    end if
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=landau_nnlf(data(:nobs), &
                                p(1), p(2))
                        else if (axis==1) then
                            expected=landau_nnlf(data(2*i-1:2*i), &
                                p(1), p(2))
                        else
                            expected=landau_nnlf(data(i:6:2), &
                                p(1), p(2))
                        end if
                        call check_value(values(i),expected,'landau_nnlf')
                    end do
                end do
            end do
        end do
    end block
    print '(a,i0)', 'native continuous reduction comparisons: ',comparisons
contains
    subroutine check_value(actual,want,label)
        !! Compare exact native/C values, including NaN/infinity and signed zeros.
        real(dp), intent(in) :: actual !! C adapter result
        real(dp), intent(in) :: want !! native vector result
        character(len=*), intent(in) :: label !! family and method under test
        if (ieee_is_nan(want)) then
            if (.not. ieee_is_nan(actual)) then
                print *, label,actual,want
                stop 9
            end if
        else
            if (actual/=want) then
                print *, label,actual,want
                stop 10
            end if
            if (actual==0.0_dp) then
                if (ieee_is_negative(actual) .neqv. ieee_is_negative(want)) stop 11
            end if
        end if
        comparisons=comparisons+1
    end subroutine check_value
end program test_continuous_likelihood_nd_c_api
