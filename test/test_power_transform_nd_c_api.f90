! SPDX-License-Identifier: MIT
program test_power_transform_nd_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_power_transform_engine, only : &
        boxcox_llf_reduce_assumed_rank, yeojohnson_llf_reduce_assumed_rank, &
        boxcox_llf_all_assumed_rank, yeojohnson_llf_all_assumed_rank
    use scifort_c_api_generated_power_transform_nd
    use scifort_power_transform_nd_bridge, only : power_boxcox_llf_reduce
    implicit none
    integer :: comparisons

    comparisons=0
    block
        real(dp), allocatable :: a1(:)
        real(dp) :: flat(2), v_all(1), want(1)
        integer :: dims(1), native_shape(0), expected_shape(1)
        integer(c_int) :: shape_buffer(1), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp]
            if (family==1) flat=flat-3.5_dp
            a1=reshape(flat,dims(:1))
            do axis=1,1
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a1,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a1,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(2_c_int,1_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(2_c_int,1_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=0) stop 3
                        expected_shape(:0)=native_shape
                    else
                        if (rank_out/=1) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a1)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a1)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(2_c_int,1_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(2_c_int,1_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=1 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a2(:,:)
        real(dp) :: flat(4), v_all(1), want(1)
        integer :: dims(2), native_shape(1), expected_shape(2)
        integer(c_int) :: shape_buffer(2), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
            if (family==1) flat=flat-3.5_dp
            a2=reshape(flat,dims(:2))
            do axis=1,2
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a2,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a2,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(4_c_int,2_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(4_c_int,2_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=1) stop 3
                        expected_shape(:1)=native_shape
                    else
                        if (rank_out/=2) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a2)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a2)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(4_c_int,2_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(4_c_int,2_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=2 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a3(:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(3), native_shape(2), expected_shape(3)
        integer(c_int) :: shape_buffer(3), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(3)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a3=reshape(flat,dims(:3))
            do axis=1,3
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a3,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a3,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,3_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,3_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=2) stop 3
                        expected_shape(:2)=native_shape
                    else
                        if (rank_out/=3) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a3)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a3)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,3_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,3_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=3 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a4(:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(4), native_shape(3), expected_shape(4)
        integer(c_int) :: shape_buffer(4), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(4)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a4=reshape(flat,dims(:4))
            do axis=1,4
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a4,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a4,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,4_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,4_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=3) stop 3
                        expected_shape(:3)=native_shape
                    else
                        if (rank_out/=4) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a4)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a4)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,4_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,4_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=4 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a5(:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(5), native_shape(4), expected_shape(5)
        integer(c_int) :: shape_buffer(5), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(5)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a5=reshape(flat,dims(:5))
            do axis=1,5
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a5,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a5,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,5_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,5_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=4) stop 3
                        expected_shape(:4)=native_shape
                    else
                        if (rank_out/=5) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a5)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a5)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,5_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,5_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=5 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a6(:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(6), native_shape(5), expected_shape(6)
        integer(c_int) :: shape_buffer(6), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(6)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a6=reshape(flat,dims(:6))
            do axis=1,6
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a6,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a6,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,6_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,6_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=5) stop 3
                        expected_shape(:5)=native_shape
                    else
                        if (rank_out/=6) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a6)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a6)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,6_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,6_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=6 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a7(:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(7), native_shape(6), expected_shape(7)
        integer(c_int) :: shape_buffer(7), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(7)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a7=reshape(flat,dims(:7))
            do axis=1,7
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a7,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a7,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,7_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,7_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=6) stop 3
                        expected_shape(:6)=native_shape
                    else
                        if (rank_out/=7) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a7)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a7)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,7_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,7_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=7 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a8(:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(8), native_shape(7), expected_shape(8)
        integer(c_int) :: shape_buffer(8), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(8)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a8=reshape(flat,dims(:8))
            do axis=1,8
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a8,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a8,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,8_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,8_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=7) stop 3
                        expected_shape(:7)=native_shape
                    else
                        if (rank_out/=8) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a8)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a8)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,8_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,8_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=8 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a9(:,:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(9), native_shape(8), expected_shape(9)
        integer(c_int) :: shape_buffer(9), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(9)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a9=reshape(flat,dims(:9))
            do axis=1,9
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a9,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a9,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,9_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,9_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=8) stop 3
                        expected_shape(:8)=native_shape
                    else
                        if (rank_out/=9) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a9)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a9)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,9_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,9_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=9 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a10(:,:,:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(10), native_shape(9), expected_shape(10)
        integer(c_int) :: shape_buffer(10), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(10)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a10=reshape(flat,dims(:10))
            do axis=1,10
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a10,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a10,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,10_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,10_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=9) stop 3
                        expected_shape(:9)=native_shape
                    else
                        if (rank_out/=10) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a10)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a10)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,10_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,10_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=10 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a11(:,:,:,:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(11), native_shape(10), expected_shape(11)
        integer(c_int) :: shape_buffer(11), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(11)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a11=reshape(flat,dims(:11))
            do axis=1,11
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a11,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a11,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,11_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,11_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=10) stop 3
                        expected_shape(:10)=native_shape
                    else
                        if (rank_out/=11) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a11)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a11)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,11_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,11_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=11 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a12(:,:,:,:,:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(12), native_shape(11), expected_shape(12)
        integer(c_int) :: shape_buffer(12), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(12)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a12=reshape(flat,dims(:12))
            do axis=1,12
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a12,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a12,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,12_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,12_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=11) stop 3
                        expected_shape(:11)=native_shape
                    else
                        if (rank_out/=12) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a12)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a12)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,12_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,12_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=12 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a13(:,:,:,:,:,:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(13), native_shape(12), expected_shape(13)
        integer(c_int) :: shape_buffer(13), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(13)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a13=reshape(flat,dims(:13))
            do axis=1,13
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a13,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a13,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,13_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,13_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=12) stop 3
                        expected_shape(:12)=native_shape
                    else
                        if (rank_out/=13) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a13)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a13)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,13_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,13_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=13 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a14(:,:,:,:,:,:,:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(14), native_shape(13), expected_shape(14)
        integer(c_int) :: shape_buffer(14), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(14)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a14=reshape(flat,dims(:14))
            do axis=1,14
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a14,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a14,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,14_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,14_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=13) stop 3
                        expected_shape(:13)=native_shape
                    else
                        if (rank_out/=14) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a14)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a14)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,14_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,14_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=14 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp), allocatable :: a15(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:)
        real(dp) :: flat(8), v_all(1), want(1)
        integer :: dims(15), native_shape(14), expected_shape(15)
        integer(c_int) :: shape_buffer(15), rank_out, status
        real(dp), allocatable :: reduced(:), values(:)
        integer :: axis, keep, count, i, family
        logical :: ok

        dims=1
        dims(1)=2
        dims(2)=2
        dims(15)=2
        do family=0,1
            flat=[1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp]
            if (family==1) flat=flat-3.5_dp
            a15=reshape(flat,dims(:15))
            do axis=1,15
                count=product(dims)/dims(axis)
                allocate(values(count))
                if (family==0) then
                    call boxcox_llf_reduce_assumed_rank(0.5_dp,a15,axis, &
                        'propagate',reduced,native_shape,ok)
                else
                    call yeojohnson_llf_reduce_assumed_rank(0.5_dp,a15,axis, &
                        'propagate',reduced,native_shape,ok)
                end if
                if (.not. ok) stop 1
                do keep=0,1
                    if (family==0) then
                        call scifort_boxcox_llf_reduce_f64(8_c_int,15_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    else
                        call scifort_yeojohnson_llf_reduce_f64(8_c_int,15_c_int,count, &
                            flat,dims,0.5_dp,axis,keep,0_c_int,values,shape_buffer,rank_out,status)
                    end if
                    if (status/=0) stop 2
                    call check(values,reduced)
                    expected_shape=0
                    if (keep==0) then
                        if (rank_out/=14) stop 3
                        expected_shape(:14)=native_shape
                    else
                        if (rank_out/=15) stop 4
                        expected_shape=dims
                        expected_shape(axis)=1
                    end if
                    if (any(shape_buffer/=expected_shape)) stop 5
                end do
                deallocate(values)
            end do
            if (family==0) then
                want(1)=boxcox_llf_all_assumed_rank(0.5_dp,a15)
            else
                want(1)=yeojohnson_llf_all_assumed_rank(0.5_dp,a15)
            end if
            do keep=0,1
                if (family==0) then
                    call scifort_boxcox_llf_reduce_f64(8_c_int,15_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                else
                    call scifort_yeojohnson_llf_reduce_f64(8_c_int,15_c_int,1_c_int, &
                        flat,dims,0.5_dp,0_c_int,keep,0_c_int,v_all,shape_buffer,rank_out,status)
                end if
                if (status/=0) stop 6
                call check(v_all,want)
                if (keep==0) then
                    if (rank_out/=0 .or. any(shape_buffer/=0)) stop 7
                else
                    if (rank_out/=15 .or. any(shape_buffer/=1)) stop 8
                end if
            end do
        end do
    end block
    block
        real(dp) :: x(2)=[1.0_dp,2.0_dp],values(1)
        integer :: dims(1)=[2],out_shape(2),rank_out,status
        call power_boxcox_llf_reduce(x,dims,0.5_dp,0,0,0,values,out_shape,rank_out,status)
        if (status/=1) stop 9
    end block
    print '(a,i0)', 'native rank-aware likelihood comparisons: ',comparisons
contains
    subroutine check(actual,expected)
        !! Compare matching native/C vectors, including NaN and infinity endpoints.
        !! n=size(actual)=size(expected)>=0; empty inputs are valid.
        real(dp), intent(in) :: actual(:) !! shape (n); flat C reduction results
        real(dp), intent(in) :: expected(:) !! shape (n); native assumed-rank results
        integer :: i

        if (size(actual)/=size(expected)) stop 10
        do i=1,size(actual)
            if (.not. (ieee_is_nan(actual(i)) .and. ieee_is_nan(expected(i)))) then
                if (actual(i)/=expected(i)) stop 11
            end if
            comparisons=comparisons+1
        end do
    end subroutine check
end program test_power_transform_nd_c_api
