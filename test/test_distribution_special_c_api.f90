! SPDX-License-Identifier: MIT
program test_distribution_special_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_size_t, c_int, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_special_distribution_helpers, only : &
        bdtr, &
        bdtrc, &
        bdtri, &
        bdtrik, &
        bdtrin, &
        chdtr, &
        chdtrc, &
        btdtria, &
        btdtrib, &
        chdtri, &
        chdtriv, &
        fdtr, &
        fdtrc, &
        fdtri, &
        fdtridfd, &
        gdtr, &
        gdtrc, &
        gdtria, &
        gdtrib, &
        gdtrix, &
        nbdtr, &
        nbdtrc, &
        nbdtri, &
        nbdtrik, &
        nbdtrin, &
        pdtr, &
        pdtrc, &
        pdtri, &
        pdtrik, &
        nrdtrimn, &
        nrdtrisd, &
        stdtr, &
        stdtridf, &
        stdtrit
    use scifort_special_noncentral_distribution_helpers, only : &
        chndtr, &
        chndtridf, &
        chndtrinc, &
        chndtrix, &
        ncfdtr, &
        ncfdtri, &
        ncfdtridfd, &
        ncfdtridfn, &
        ncfdtrinc, &
        nctdtr, &
        nctdtridf, &
        nctdtrinc, &
        nctdtrit
    use scifort_c_api_generated_distribution_special
    implicit none
    real(dp), target :: args(5,4), actual(5)
    real(dp) :: expected(5), scalar, nan, pinf
    integer(c_int) :: status
    integer :: i, cases

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    cases = 0

    ! bdtr
    args(:,1) = 2.2_dp
    args(:,2) = 5.0_dp
    args(:,3) = 0.3_dp
    args(:,1) = [2.2_dp, 2.3100000000000005_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = bdtr(args(i,1), int(args(i,2)), args(i,3))
        end if
        scalar = scifort_bdtr_f64(args(i,1), 5.0_dp, 0.3_dp)
        call compare_one('bdtr scalar', expected(i), scalar)
    end do
    call scifort_bdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        5.0_dp, 0.3_dp, c_loc(actual), status)
    call compare('bdtr uniform')
    args(2,2) = 6.0_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = bdtr(args(i,1), int(args(i,2)), args(i,3))
        end if
    end do
    call scifort_bdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('bdtr elementwise')

    ! bdtrc
    args(:,1) = 2.2_dp
    args(:,2) = 5.0_dp
    args(:,3) = 0.3_dp
    args(:,1) = [2.2_dp, 2.3100000000000005_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = bdtrc(args(i,1), int(args(i,2)), args(i,3))
        end if
        scalar = scifort_bdtrc_f64(args(i,1), 5.0_dp, 0.3_dp)
        call compare_one('bdtrc scalar', expected(i), scalar)
    end do
    call scifort_bdtrc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        5.0_dp, 0.3_dp, c_loc(actual), status)
    call compare('bdtrc uniform')
    args(2,2) = 6.0_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = bdtrc(args(i,1), int(args(i,2)), args(i,3))
        end if
    end do
    call scifort_bdtrc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('bdtrc elementwise')

    ! bdtri
    args(:,1) = 2.2_dp
    args(:,2) = 5.0_dp
    args(:,3) = 0.7_dp
    args(:,1) = [2.2_dp, 2.3100000000000005_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = bdtri(args(i,1), int(args(i,2)), args(i,3))
        end if
        scalar = scifort_bdtri_f64(args(i,1), 5.0_dp, 0.7_dp)
        call compare_one('bdtri scalar', expected(i), scalar)
    end do
    call scifort_bdtri_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        5.0_dp, 0.7_dp, c_loc(actual), status)
    call compare('bdtri uniform')
    args(2,2) = 6.0_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = bdtri(args(i,1), int(args(i,2)), args(i,3))
        end if
    end do
    call scifort_bdtri_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('bdtri elementwise')

    ! bdtrik
    args(:,1) = 0.2_dp
    args(:,2) = 10.0_dp
    args(:,3) = 0.4_dp
    args(:,1) = [0.2_dp, 0.21000000000000002_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = bdtrik(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_bdtrik_f64(args(i,1), 10.0_dp, 0.4_dp)
        call compare_one('bdtrik scalar', expected(i), scalar)
    end do
    call scifort_bdtrik_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        10.0_dp, 0.4_dp, c_loc(actual), status)
    call compare('bdtrik uniform')
    args(2,2) = 10.5_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = bdtrik(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_bdtrik_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('bdtrik elementwise')

    ! bdtrin
    args(:,1) = 3.0_dp
    args(:,2) = 0.2_dp
    args(:,3) = 0.4_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = bdtrin(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_bdtrin_f64(args(i,1), 0.2_dp, 0.4_dp)
        call compare_one('bdtrin scalar', expected(i), scalar)
    end do
    call scifort_bdtrin_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.2_dp, 0.4_dp, c_loc(actual), status)
    call compare('bdtrin uniform')
    args(2,2) = 0.21000000000000002_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = bdtrin(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_bdtrin_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('bdtrin elementwise')

    ! chdtr
    args(:,1) = 3.0_dp
    args(:,2) = 2.0_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chdtr(args(i,1), args(i,2))
        end if
        scalar = scifort_chdtr_f64(args(i,1), 2.0_dp)
        call compare_one('chdtr scalar', expected(i), scalar)
    end do
    call scifort_chdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.0_dp, c_loc(actual), status)
    call compare('chdtr uniform')
    args(2,2) = 2.1_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chdtr(args(i,1), args(i,2))
        end if
    end do
    call scifort_chdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('chdtr elementwise')

    ! chdtrc
    args(:,1) = 3.0_dp
    args(:,2) = 2.0_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chdtrc(args(i,1), args(i,2))
        end if
        scalar = scifort_chdtrc_f64(args(i,1), 2.0_dp)
        call compare_one('chdtrc scalar', expected(i), scalar)
    end do
    call scifort_chdtrc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.0_dp, c_loc(actual), status)
    call compare('chdtrc uniform')
    args(2,2) = 2.1_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chdtrc(args(i,1), args(i,2))
        end if
    end do
    call scifort_chdtrc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('chdtrc elementwise')

    ! btdtria
    args(:,1) = 0.3_dp
    args(:,2) = 2.5_dp
    args(:,3) = 0.4_dp
    args(:,1) = [0.3_dp, 0.315_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = btdtria(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_btdtria_f64(args(i,1), 2.5_dp, 0.4_dp)
        call compare_one('btdtria scalar', expected(i), scalar)
    end do
    call scifort_btdtria_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.5_dp, 0.4_dp, c_loc(actual), status)
    call compare('btdtria uniform')
    args(2,2) = 2.625_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = btdtria(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_btdtria_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('btdtria elementwise')

    ! btdtrib
    args(:,1) = 2.5_dp
    args(:,2) = 0.3_dp
    args(:,3) = 0.4_dp
    args(:,1) = [2.5_dp, 2.625_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = btdtrib(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_btdtrib_f64(args(i,1), 0.3_dp, 0.4_dp)
        call compare_one('btdtrib scalar', expected(i), scalar)
    end do
    call scifort_btdtrib_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, 0.4_dp, c_loc(actual), status)
    call compare('btdtrib uniform')
    args(2,2) = 0.315_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = btdtrib(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_btdtrib_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('btdtrib elementwise')

    ! chdtri
    args(:,1) = 3.0_dp
    args(:,2) = 0.7_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chdtri(args(i,1), args(i,2))
        end if
        scalar = scifort_chdtri_f64(args(i,1), 0.7_dp)
        call compare_one('chdtri scalar', expected(i), scalar)
    end do
    call scifort_chdtri_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('chdtri uniform')
    args(2,2) = 0.735_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chdtri(args(i,1), args(i,2))
        end if
    end do
    call scifort_chdtri_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('chdtri elementwise')

    ! chdtriv
    args(:,1) = 0.2_dp
    args(:,2) = 5.0_dp
    args(:,1) = [0.2_dp, 0.21000000000000002_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chdtriv(args(i,1), args(i,2))
        end if
        scalar = scifort_chdtriv_f64(args(i,1), 5.0_dp)
        call compare_one('chdtriv scalar', expected(i), scalar)
    end do
    call scifort_chdtriv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        5.0_dp, c_loc(actual), status)
    call compare('chdtriv uniform')
    args(2,2) = 5.25_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chdtriv(args(i,1), args(i,2))
        end if
    end do
    call scifort_chdtriv_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('chdtriv elementwise')

    ! fdtr
    args(:,1) = 3.0_dp
    args(:,2) = 4.0_dp
    args(:,3) = 2.0_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = fdtr(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_fdtr_f64(args(i,1), 4.0_dp, 2.0_dp)
        call compare_one('fdtr scalar', expected(i), scalar)
    end do
    call scifort_fdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        4.0_dp, 2.0_dp, c_loc(actual), status)
    call compare('fdtr uniform')
    args(2,2) = 4.2_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = fdtr(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_fdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('fdtr elementwise')

    ! fdtrc
    args(:,1) = 3.0_dp
    args(:,2) = 4.0_dp
    args(:,3) = 2.0_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = fdtrc(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_fdtrc_f64(args(i,1), 4.0_dp, 2.0_dp)
        call compare_one('fdtrc scalar', expected(i), scalar)
    end do
    call scifort_fdtrc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        4.0_dp, 2.0_dp, c_loc(actual), status)
    call compare('fdtrc uniform')
    args(2,2) = 4.2_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = fdtrc(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_fdtrc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('fdtrc elementwise')

    ! fdtri
    args(:,1) = 3.0_dp
    args(:,2) = 4.0_dp
    args(:,3) = 0.7_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = fdtri(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_fdtri_f64(args(i,1), 4.0_dp, 0.7_dp)
        call compare_one('fdtri scalar', expected(i), scalar)
    end do
    call scifort_fdtri_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        4.0_dp, 0.7_dp, c_loc(actual), status)
    call compare('fdtri uniform')
    args(2,2) = 4.2_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = fdtri(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_fdtri_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('fdtri elementwise')

    ! fdtridfd
    args(:,1) = 3.0_dp
    args(:,2) = 0.7_dp
    args(:,3) = 1.5_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = fdtridfd(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_fdtridfd_f64(args(i,1), 0.7_dp, 1.5_dp)
        call compare_one('fdtridfd scalar', expected(i), scalar)
    end do
    call scifort_fdtridfd_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, 1.5_dp, c_loc(actual), status)
    call compare('fdtridfd uniform')
    args(2,2) = 0.735_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = fdtridfd(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_fdtridfd_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('fdtridfd elementwise')

    ! gdtr
    args(:,1) = 2.0_dp
    args(:,2) = 3.0_dp
    args(:,3) = 4.0_dp
    args(:,1) = [2.0_dp, 2.1_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = gdtr(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_gdtr_f64(args(i,1), 3.0_dp, 4.0_dp)
        call compare_one('gdtr scalar', expected(i), scalar)
    end do
    call scifort_gdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, 4.0_dp, c_loc(actual), status)
    call compare('gdtr uniform')
    args(2,2) = 3.1500000000000004_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = gdtr(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_gdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('gdtr elementwise')

    ! gdtrc
    args(:,1) = 2.0_dp
    args(:,2) = 3.0_dp
    args(:,3) = 4.0_dp
    args(:,1) = [2.0_dp, 2.1_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = gdtrc(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_gdtrc_f64(args(i,1), 3.0_dp, 4.0_dp)
        call compare_one('gdtrc scalar', expected(i), scalar)
    end do
    call scifort_gdtrc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, 4.0_dp, c_loc(actual), status)
    call compare('gdtrc uniform')
    args(2,2) = 3.1500000000000004_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = gdtrc(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_gdtrc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('gdtrc elementwise')

    ! gdtria
    args(:,1) = 0.7_dp
    args(:,2) = 3.0_dp
    args(:,3) = 4.0_dp
    args(:,1) = [0.7_dp, 0.735_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = gdtria(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_gdtria_f64(args(i,1), 3.0_dp, 4.0_dp)
        call compare_one('gdtria scalar', expected(i), scalar)
    end do
    call scifort_gdtria_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, 4.0_dp, c_loc(actual), status)
    call compare('gdtria uniform')
    args(2,2) = 3.1500000000000004_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = gdtria(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_gdtria_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('gdtria elementwise')

    ! gdtrib
    args(:,1) = 2.0_dp
    args(:,2) = 0.7_dp
    args(:,3) = 1.5_dp
    args(:,1) = [2.0_dp, 2.1_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = gdtrib(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_gdtrib_f64(args(i,1), 0.7_dp, 1.5_dp)
        call compare_one('gdtrib scalar', expected(i), scalar)
    end do
    call scifort_gdtrib_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, 1.5_dp, c_loc(actual), status)
    call compare('gdtrib uniform')
    args(2,2) = 0.735_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = gdtrib(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_gdtrib_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('gdtrib elementwise')

    ! gdtrix
    args(:,1) = 2.0_dp
    args(:,2) = 3.0_dp
    args(:,3) = 0.7_dp
    args(:,1) = [2.0_dp, 2.1_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = gdtrix(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_gdtrix_f64(args(i,1), 3.0_dp, 0.7_dp)
        call compare_one('gdtrix scalar', expected(i), scalar)
    end do
    call scifort_gdtrix_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, 0.7_dp, c_loc(actual), status)
    call compare('gdtrix uniform')
    args(2,2) = 3.1500000000000004_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = gdtrix(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_gdtrix_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('gdtrix elementwise')

    ! nbdtr
    args(:,1) = 2.0_dp
    args(:,2) = 3.0_dp
    args(:,3) = 0.4_dp
    args(:,1) = [2.0_dp, 3.0_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtr(int(args(i,1)), int(args(i,2)), args(i,3))
        end if
        scalar = scifort_nbdtr_f64(args(i,1), 3.0_dp, 0.4_dp)
        call compare_one('nbdtr scalar', expected(i), scalar)
    end do
    call scifort_nbdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, 0.4_dp, c_loc(actual), status)
    call compare('nbdtr uniform')
    args(2,2) = 4.0_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtr(int(args(i,1)), int(args(i,2)), args(i,3))
        end if
    end do
    call scifort_nbdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nbdtr elementwise')

    ! nbdtrc
    args(:,1) = 2.0_dp
    args(:,2) = 3.0_dp
    args(:,3) = 0.4_dp
    args(:,1) = [2.0_dp, 3.0_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtrc(int(args(i,1)), int(args(i,2)), args(i,3))
        end if
        scalar = scifort_nbdtrc_f64(args(i,1), 3.0_dp, 0.4_dp)
        call compare_one('nbdtrc scalar', expected(i), scalar)
    end do
    call scifort_nbdtrc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, 0.4_dp, c_loc(actual), status)
    call compare('nbdtrc uniform')
    args(2,2) = 4.0_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtrc(int(args(i,1)), int(args(i,2)), args(i,3))
        end if
    end do
    call scifort_nbdtrc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nbdtrc elementwise')

    ! nbdtri
    args(:,1) = 2.0_dp
    args(:,2) = 3.0_dp
    args(:,3) = 0.7_dp
    args(:,1) = [2.0_dp, 3.0_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtri(int(args(i,1)), int(args(i,2)), args(i,3))
        end if
        scalar = scifort_nbdtri_f64(args(i,1), 3.0_dp, 0.7_dp)
        call compare_one('nbdtri scalar', expected(i), scalar)
    end do
    call scifort_nbdtri_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, 0.7_dp, c_loc(actual), status)
    call compare('nbdtri uniform')
    args(2,2) = 4.0_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtri(int(args(i,1)), int(args(i,2)), args(i,3))
        end if
    end do
    call scifort_nbdtri_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nbdtri elementwise')

    ! nbdtrik
    args(:,1) = 0.2_dp
    args(:,2) = 5.0_dp
    args(:,3) = 0.4_dp
    args(:,1) = [0.2_dp, 0.21000000000000002_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nbdtrik(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nbdtrik_f64(args(i,1), 5.0_dp, 0.4_dp)
        call compare_one('nbdtrik scalar', expected(i), scalar)
    end do
    call scifort_nbdtrik_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        5.0_dp, 0.4_dp, c_loc(actual), status)
    call compare('nbdtrik uniform')
    args(2,2) = 5.25_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtrik(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nbdtrik_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nbdtrik elementwise')

    ! nbdtrin
    args(:,1) = 3.0_dp
    args(:,2) = 0.2_dp
    args(:,3) = 0.4_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nbdtrin(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nbdtrin_f64(args(i,1), 0.2_dp, 0.4_dp)
        call compare_one('nbdtrin scalar', expected(i), scalar)
    end do
    call scifort_nbdtrin_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.2_dp, 0.4_dp, c_loc(actual), status)
    call compare('nbdtrin uniform')
    args(2,2) = 0.21000000000000002_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nbdtrin(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nbdtrin_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nbdtrin elementwise')

    ! pdtr
    args(:,1) = 2.2_dp
    args(:,2) = 3.0_dp
    args(:,1) = [2.2_dp, 2.3100000000000005_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = pdtr(args(i,1), args(i,2))
        end if
        scalar = scifort_pdtr_f64(args(i,1), 3.0_dp)
        call compare_one('pdtr scalar', expected(i), scalar)
    end do
    call scifort_pdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('pdtr uniform')
    args(2,2) = 3.1500000000000004_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = pdtr(args(i,1), args(i,2))
        end if
    end do
    call scifort_pdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('pdtr elementwise')

    ! pdtrc
    args(:,1) = 2.2_dp
    args(:,2) = 3.0_dp
    args(:,1) = [2.2_dp, 2.3100000000000005_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = pdtrc(args(i,1), args(i,2))
        end if
        scalar = scifort_pdtrc_f64(args(i,1), 3.0_dp)
        call compare_one('pdtrc scalar', expected(i), scalar)
    end do
    call scifort_pdtrc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('pdtrc uniform')
    args(2,2) = 3.1500000000000004_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = pdtrc(args(i,1), args(i,2))
        end if
    end do
    call scifort_pdtrc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('pdtrc elementwise')

    ! pdtri
    args(:,1) = 2.2_dp
    args(:,2) = 0.7_dp
    args(:,1) = [2.2_dp, 2.3100000000000005_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = pdtri(args(i,1), args(i,2))
        end if
        scalar = scifort_pdtri_f64(args(i,1), 0.7_dp)
        call compare_one('pdtri scalar', expected(i), scalar)
    end do
    call scifort_pdtri_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('pdtri uniform')
    args(2,2) = 0.735_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = pdtri(args(i,1), args(i,2))
        end if
    end do
    call scifort_pdtri_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('pdtri elementwise')

    ! pdtrik
    args(:,1) = 0.2_dp
    args(:,2) = 5.0_dp
    args(:,1) = [0.2_dp, 0.21000000000000002_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = pdtrik(args(i,1), args(i,2))
        end if
        scalar = scifort_pdtrik_f64(args(i,1), 5.0_dp)
        call compare_one('pdtrik scalar', expected(i), scalar)
    end do
    call scifort_pdtrik_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        5.0_dp, c_loc(actual), status)
    call compare('pdtrik uniform')
    args(2,2) = 5.25_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = pdtrik(args(i,1), args(i,2))
        end if
    end do
    call scifort_pdtrik_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('pdtrik elementwise')

    ! nrdtrimn
    args(:,1) = 0.1_dp
    args(:,2) = 2.0_dp
    args(:,3) = 3.0_dp
    args(:,1) = [0.1_dp, 0.10500000000000001_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nrdtrimn(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nrdtrimn_f64(args(i,1), 2.0_dp, 3.0_dp)
        call compare_one('nrdtrimn scalar', expected(i), scalar)
    end do
    call scifort_nrdtrimn_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.0_dp, 3.0_dp, c_loc(actual), status)
    call compare('nrdtrimn uniform')
    args(2,2) = 2.1_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nrdtrimn(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nrdtrimn_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nrdtrimn elementwise')

    ! nrdtrisd
    args(:,1) = 0.0_dp
    args(:,2) = 0.9_dp
    args(:,3) = 1.0_dp
    args(:,1) = [0.0_dp, 0.0_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nrdtrisd(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nrdtrisd_f64(args(i,1), 0.9_dp, 1.0_dp)
        call compare_one('nrdtrisd scalar', expected(i), scalar)
    end do
    call scifort_nrdtrisd_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.9_dp, 1.0_dp, c_loc(actual), status)
    call compare('nrdtrisd uniform')
    args(2,2) = 0.9450000000000001_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nrdtrisd(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nrdtrisd_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nrdtrisd elementwise')

    ! stdtr
    args(:,1) = 3.0_dp
    args(:,2) = 2.0_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = stdtr(args(i,1), args(i,2))
        end if
        scalar = scifort_stdtr_f64(args(i,1), 2.0_dp)
        call compare_one('stdtr scalar', expected(i), scalar)
    end do
    call scifort_stdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.0_dp, c_loc(actual), status)
    call compare('stdtr uniform')
    args(2,2) = 2.1_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = stdtr(args(i,1), args(i,2))
        end if
    end do
    call scifort_stdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('stdtr elementwise')

    ! stdtridf
    args(:,1) = 0.9_dp
    args(:,2) = 2.0_dp
    args(:,1) = [0.9_dp, 0.9450000000000001_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = stdtridf(args(i,1), args(i,2))
        end if
        scalar = scifort_stdtridf_f64(args(i,1), 2.0_dp)
        call compare_one('stdtridf scalar', expected(i), scalar)
    end do
    call scifort_stdtridf_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.0_dp, c_loc(actual), status)
    call compare('stdtridf uniform')
    args(2,2) = 2.1_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = stdtridf(args(i,1), args(i,2))
        end if
    end do
    call scifort_stdtridf_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('stdtridf elementwise')

    ! stdtrit
    args(:,1) = 3.0_dp
    args(:,2) = 0.7_dp
    args(:,1) = [3.0_dp, 3.1500000000000004_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = stdtrit(args(i,1), args(i,2))
        end if
        scalar = scifort_stdtrit_f64(args(i,1), 0.7_dp)
        call compare_one('stdtrit scalar', expected(i), scalar)
    end do
    call scifort_stdtrit_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('stdtrit uniform')
    args(2,2) = 0.735_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = stdtrit(args(i,1), args(i,2))
        end if
    end do
    call scifort_stdtrit_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('stdtrit elementwise')

    ! chndtr
    args(:,1) = 5.0_dp
    args(:,2) = 4.0_dp
    args(:,3) = 2.0_dp
    args(:,1) = [5.0_dp, 5.25_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chndtr(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_chndtr_f64(args(i,1), 4.0_dp, 2.0_dp)
        call compare_one('chndtr scalar', expected(i), scalar)
    end do
    call scifort_chndtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        4.0_dp, 2.0_dp, c_loc(actual), status)
    call compare('chndtr uniform')
    args(2,2) = 4.2_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chndtr(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_chndtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('chndtr elementwise')

    ! chndtridf
    args(:,1) = 5.0_dp
    args(:,2) = 0.48196384244277046_dp
    args(:,3) = 2.0_dp
    args(:,1) = [5.0_dp, 5.25_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chndtridf(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_chndtridf_f64(args(i,1), 0.48196384244277046_dp, 2.0_dp)
        call compare_one('chndtridf scalar', expected(i), scalar)
    end do
    call scifort_chndtridf_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.48196384244277046_dp, 2.0_dp, c_loc(actual), status)
    call compare('chndtridf uniform')
    args(2,2) = 0.5060620345649091_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chndtridf(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_chndtridf_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('chndtridf elementwise')

    ! chndtrinc
    args(:,1) = 5.0_dp
    args(:,2) = 4.0_dp
    args(:,3) = 0.48196384244277046_dp
    args(:,1) = [5.0_dp, 5.25_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chndtrinc(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_chndtrinc_f64(args(i,1), 4.0_dp, 0.48196384244277046_dp)
        call compare_one('chndtrinc scalar', expected(i), scalar)
    end do
    call scifort_chndtrinc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        4.0_dp, 0.48196384244277046_dp, c_loc(actual), status)
    call compare('chndtrinc uniform')
    args(2,2) = 4.2_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chndtrinc(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_chndtrinc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('chndtrinc elementwise')

    ! chndtrix
    args(:,1) = 0.7_dp
    args(:,2) = 4.0_dp
    args(:,3) = 2.0_dp
    args(:,1) = [0.7_dp, 0.735_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = chndtrix(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_chndtrix_f64(args(i,1), 4.0_dp, 2.0_dp)
        call compare_one('chndtrix scalar', expected(i), scalar)
    end do
    call scifort_chndtrix_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        4.0_dp, 2.0_dp, c_loc(actual), status)
    call compare('chndtrix uniform')
    args(2,2) = 4.2_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = chndtrix(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_chndtrix_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('chndtrix elementwise')

    ! ncfdtr
    args(:,1) = 5.0_dp
    args(:,2) = 10.0_dp
    args(:,3) = 2.0_dp
    args(:,4) = 1.5_dp
    args(:,1) = [5.0_dp, 5.25_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = ncfdtr(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
        scalar = scifort_ncfdtr_f64(args(i,1), 10.0_dp, 2.0_dp, 1.5_dp)
        call compare_one('ncfdtr scalar', expected(i), scalar)
    end do
    call scifort_ncfdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        10.0_dp, 2.0_dp, 1.5_dp, c_loc(actual), status)
    call compare('ncfdtr uniform')
    args(2,2) = 10.5_dp
    args(3,4) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = ncfdtr(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
    end do
    call scifort_ncfdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), args(:,4), actual, status)
    call compare('ncfdtr elementwise')

    ! ncfdtri
    args(:,1) = 5.0_dp
    args(:,2) = 10.0_dp
    args(:,3) = 2.0_dp
    args(:,4) = 0.7_dp
    args(:,1) = [5.0_dp, 5.25_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = ncfdtri(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
        scalar = scifort_ncfdtri_f64(args(i,1), 10.0_dp, 2.0_dp, 0.7_dp)
        call compare_one('ncfdtri scalar', expected(i), scalar)
    end do
    call scifort_ncfdtri_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        10.0_dp, 2.0_dp, 0.7_dp, c_loc(actual), status)
    call compare('ncfdtri uniform')
    args(2,2) = 10.5_dp
    args(3,4) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = ncfdtri(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
    end do
    call scifort_ncfdtri_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), args(:,4), actual, status)
    call compare('ncfdtri elementwise')

    ! ncfdtridfd
    args(:,1) = 5.0_dp
    args(:,2) = 0.5640340505917344_dp
    args(:,3) = 2.0_dp
    args(:,4) = 1.5_dp
    args(:,1) = [5.0_dp, 5.25_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = ncfdtridfd(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
        scalar = scifort_ncfdtridfd_f64(args(i,1), 0.5640340505917344_dp, 2.0_dp, 1.5_dp)
        call compare_one('ncfdtridfd scalar', expected(i), scalar)
    end do
    call scifort_ncfdtridfd_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.5640340505917344_dp, 2.0_dp, 1.5_dp, c_loc(actual), status)
    call compare('ncfdtridfd uniform')
    args(2,2) = 0.5922357531213212_dp
    args(3,4) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = ncfdtridfd(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
    end do
    call scifort_ncfdtridfd_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), args(:,4), actual, status)
    call compare('ncfdtridfd elementwise')

    ! ncfdtridfn
    args(:,1) = 0.5640340505917344_dp
    args(:,2) = 10.0_dp
    args(:,3) = 2.0_dp
    args(:,4) = 1.5_dp
    args(:,1) = [0.5640340505917344_dp, 0.5922357531213212_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = ncfdtridfn(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
        scalar = scifort_ncfdtridfn_f64(args(i,1), 10.0_dp, 2.0_dp, 1.5_dp)
        call compare_one('ncfdtridfn scalar', expected(i), scalar)
    end do
    call scifort_ncfdtridfn_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        10.0_dp, 2.0_dp, 1.5_dp, c_loc(actual), status)
    call compare('ncfdtridfn uniform')
    args(2,2) = 10.5_dp
    args(3,4) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = ncfdtridfn(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
    end do
    call scifort_ncfdtridfn_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), args(:,4), actual, status)
    call compare('ncfdtridfn elementwise')

    ! ncfdtrinc
    args(:,1) = 5.0_dp
    args(:,2) = 10.0_dp
    args(:,3) = 0.5640340505917344_dp
    args(:,4) = 1.5_dp
    args(:,1) = [5.0_dp, 5.25_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = ncfdtrinc(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
        scalar = scifort_ncfdtrinc_f64(args(i,1), 10.0_dp, 0.5640340505917344_dp, 1.5_dp)
        call compare_one('ncfdtrinc scalar', expected(i), scalar)
    end do
    call scifort_ncfdtrinc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        10.0_dp, 0.5640340505917344_dp, 1.5_dp, c_loc(actual), status)
    call compare('ncfdtrinc uniform')
    args(2,2) = 10.5_dp
    args(3,4) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = ncfdtrinc(args(i,1), args(i,2), args(i,3), args(i,4))
        end if
    end do
    call scifort_ncfdtrinc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), args(:,4), actual, status)
    call compare('ncfdtrinc elementwise')

    ! nctdtr
    args(:,1) = 8.0_dp
    args(:,2) = 1.25_dp
    args(:,3) = 0.5_dp
    args(:,1) = [8.0_dp, 8.4_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nctdtr(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nctdtr_f64(args(i,1), 1.25_dp, 0.5_dp)
        call compare_one('nctdtr scalar', expected(i), scalar)
    end do
    call scifort_nctdtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.25_dp, 0.5_dp, c_loc(actual), status)
    call compare('nctdtr uniform')
    args(2,2) = 1.3125_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nctdtr(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nctdtr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nctdtr elementwise')

    ! nctdtridf
    args(:,1) = 0.22372827804528184_dp
    args(:,2) = 1.25_dp
    args(:,3) = 0.5_dp
    args(:,1) = [0.22372827804528184_dp, 0.23491469194754594_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nctdtridf(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nctdtridf_f64(args(i,1), 1.25_dp, 0.5_dp)
        call compare_one('nctdtridf scalar', expected(i), scalar)
    end do
    call scifort_nctdtridf_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.25_dp, 0.5_dp, c_loc(actual), status)
    call compare('nctdtridf uniform')
    args(2,2) = 1.3125_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nctdtridf(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nctdtridf_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nctdtridf elementwise')

    ! nctdtrinc
    args(:,1) = 8.0_dp
    args(:,2) = 0.22372827804528184_dp
    args(:,3) = 0.5_dp
    args(:,1) = [8.0_dp, 8.4_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nctdtrinc(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nctdtrinc_f64(args(i,1), 0.22372827804528184_dp, 0.5_dp)
        call compare_one('nctdtrinc scalar', expected(i), scalar)
    end do
    call scifort_nctdtrinc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.22372827804528184_dp, 0.5_dp, c_loc(actual), status)
    call compare('nctdtrinc uniform')
    args(2,2) = 0.23491469194754594_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nctdtrinc(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nctdtrinc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nctdtrinc elementwise')

    ! nctdtrit
    args(:,1) = 8.0_dp
    args(:,2) = 1.25_dp
    args(:,3) = 0.7_dp
    args(:,1) = [8.0_dp, 8.4_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        if (i == 4) then
            expected(i) = nan
        else
            expected(i) = nctdtrit(args(i,1), args(i,2), args(i,3))
        end if
        scalar = scifort_nctdtrit_f64(args(i,1), 1.25_dp, 0.7_dp)
        call compare_one('nctdtrit scalar', expected(i), scalar)
    end do
    call scifort_nctdtrit_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.25_dp, 0.7_dp, c_loc(actual), status)
    call compare('nctdtrit uniform')
    args(2,2) = 1.3125_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        if (i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = nctdtrit(args(i,1), args(i,2), args(i,3))
        end if
    end do
    call scifort_nctdtrit_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('nctdtrit elementwise')

    ! Count flooring stays in real arithmetic beyond the default integer range.
    call compare_one('large bdtr invalid support', nan, bdtr(1.0e10_dp, 5, 0.3_dp))
    call compare_one('large bdtrc invalid support', nan, bdtrc(1.0e10_dp, 5, 0.3_dp))
    call compare_one('large bdtri invalid support', nan, bdtri(1.0e10_dp, 5, 0.3_dp))
    call compare_one('large pdtr zero mean', 1.0_dp, pdtr(1.0e10_dp, 0.0_dp))
    call compare_one('large pdtrc zero mean', 0.0_dp, pdtrc(1.0e10_dp, 0.0_dp))
    call compare_one('large pdtri endpoint', 0.0_dp, pdtri(1.0e10_dp, 1.0_dp))
    call compare_one('maximum trial support', 1.0_dp, bdtr(2147483647.75_dp, 2147483647, 0.3_dp))
    print '(a,i0)', 'distribution special native/C values: ', cases
contains
    subroutine compare(label)
        character(*), intent(in) :: label !! helper and calling form
        integer :: j
        if (status /= 0) then
            print *, label, ': unexpected status', status
            stop 1
        end if
        do j = 1, 5
            call compare_one(label, expected(j), actual(j))
        end do
    end subroutine compare

    subroutine compare_one(label, wanted, got)
        character(*), intent(in) :: label !! check description
        real(dp), intent(in) :: wanted !! native reference or mathematical endpoint
        real(dp), intent(in) :: got !! value obtained through the calling form
        if (ieee_is_nan(wanted) .and. ieee_is_nan(got)) then
            cases = cases + 1
            return
        end if
        if (wanted /= got) then
            print *, label, ': mismatch', wanted, got
            stop 2
        end if
        cases = cases + 1
    end subroutine compare_one
end program test_distribution_special_c_api
