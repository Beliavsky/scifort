! SPDX-License-Identifier: MIT
program test_lambert_reductions_c_api
    use scifort_kinds, only : dp
    use scifort_lambert_w
    use scifort_special_reductions_low
    use scifort_c_api_generated_lambert_values
    use scifort_c_api_generated_real_reductions
    use scifort_c_api_generated_complex_reductions
    use scifort_special_reductions_high_rank, only : logsumexp_keepdims, &
        logsumexp_signed_keepdims, softmax, log_softmax
    use scifort_special_reductions_high_rank_weighted_6_10, only : &
        logsumexp_keepdims, logsumexp_signed_keepdims
    use scifort_special_reductions_high_rank_weighted_11_15, only : &
        logsumexp_keepdims, logsumexp_signed_keepdims
    implicit none
    real(dp) :: x(2), m(2,3), b(2), bm(2,3), out(12), logs(12), signs(12)
    complex(dp) :: z(2), zm(2,3), cb(2), cbm(2,3), c0
    real(dp) :: r0, s0
    real(dp), allocatable :: re(:), se(:), rm(:,:)
    complex(dp), allocatable :: ce(:), cse(:), cm(:,:)
    integer :: status
    x=[1.0_dp,2.0_dp]
    m=reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp],[2,3])
    b=1.0_dp
    bm=1.0_dp
    z=cmplx(x,0.1_dp*x,kind=dp)
    zm=cmplx(m,0.1_dp*m,kind=dp)
    cb=cmplx(b,0.0_dp,kind=dp)
    cbm=cmplx(bm,0.0_dp,kind=dp)
    call scifort_complex_lambertw_f64( &
        1, &
        pairs(z(1:1)), &
        0, &
        8.0_dp*epsilon(1.0_dp), &
        out, &
        status)
    call check(status == 0)
    c0=lambertw(z(1),0,8.0_dp*epsilon(1.0_dp))
    call check(cmplx(out(1),out(2),kind=dp) == c0)
    call scifort_complex_lambertw_array_f64( &
        2, &
        pairs(z), &
        0, &
        8.0_dp*epsilon(1.0_dp), &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:4)) == lambertw(z,0,8.0_dp*epsilon(1.0_dp))))
    call scifort_complex_wrightomega_f64( &
        1, &
        pairs(z(1:1)), &
        out, &
        status)
    call check(status == 0)
    c0=wrightomega(z(1))
    call check(cmplx(out(1),out(2),kind=dp) == c0)
    call scifort_complex_wrightomega_array_f64( &
        2, &
        pairs(z), &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:4)) == wrightomega(z)))
    call scifort_wrightomega_f64( &
        x(1), &
        out(1), &
        status)
    call check(status == 0)
    call check(out(1) == wrightomega(x(1)))
    call scifort_wrightomega_array_f64( &
        2, &
        x, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:2) == wrightomega(x)))
    re=[logsumexp(x,b=b)]
    call scifort_logsumexp_1d_f64( &
        2, &
        1, &
        x, &
        b, &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    re=[logsumexp(m,b=bm)]
    call scifort_logsumexp_2d_all_f64( &
        2, &
        3, &
        1, &
        m, &
        bm, &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    re=logsumexp(m,dim=1,b=bm)
    call scifort_logsumexp_2d_columns_f64( &
        2, &
        3, &
        m, &
        bm, &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    re=logsumexp(m,dim=2,b=bm)
    call scifort_logsumexp_2d_rows_f64( &
        2, &
        3, &
        m, &
        bm, &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    call logsumexp_signed(x,r0,s0,b=b)
    re=[r0]
    se=[s0]
    call scifort_logsumexp_signed_1d_f64( &
        2, &
        1, &
        x, &
        b, &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(signs(1:size(se)) == se))
    call logsumexp_signed(m,r0,s0,b=bm)
    re=[r0]
    se=[s0]
    call scifort_logsumexp_signed_2d_all_f64( &
        2, &
        3, &
        1, &
        m, &
        bm, &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(signs(1:size(se)) == se))
    call logsumexp_signed(m,1,re,se,b=bm)
    call scifort_logsumexp_signed_2d_columns_f64( &
        2, &
        3, &
        m, &
        bm, &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(signs(1:size(se)) == se))
    call logsumexp_signed(m,2,re,se,b=bm)
    call scifort_logsumexp_signed_2d_rows_f64( &
        2, &
        3, &
        m, &
        bm, &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(signs(1:size(se)) == se))
    re=softmax(x)
    call scifort_softmax_1d_f64( &
        2, &
        x, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    rm=softmax(m,1)
    re=reshape(rm,[6])
    call scifort_softmax_2d_f64( &
        2, &
        3, &
        m, &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    re=log_softmax(x)
    call scifort_log_softmax_1d_f64( &
        2, &
        x, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    rm=log_softmax(m,1)
    re=reshape(rm,[6])
    call scifort_log_softmax_2d_f64( &
        2, &
        3, &
        m, &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(out(1:size(re)) == re))
    ce=[logsumexp(z,b=cb)]
    call scifort_complex_logsumexp_1d_f64( &
        2, &
        1, &
        pairs(z), &
        pairs(cb), &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    ce=[logsumexp(zm,b=cbm)]
    call scifort_complex_logsumexp_2d_all_f64( &
        2, &
        3, &
        1, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    ce=logsumexp(zm,dim=1,b=cbm)
    call scifort_complex_logsumexp_2d_columns_f64( &
        2, &
        3, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    ce=logsumexp(zm,dim=2,b=cbm)
    call scifort_complex_logsumexp_2d_rows_f64( &
        2, &
        3, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    call logsumexp_signed(z,r0,c0,b=cb)
    re=[r0]
    cse=[c0]
    call scifort_complex_logsumexp_signed_1d_f64( &
        2, &
        1, &
        pairs(z), &
        pairs(cb), &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(decode(signs(1:2*size(cse))) == cse))
    call logsumexp_signed(zm,r0,c0,b=cbm)
    re=[r0]
    cse=[c0]
    call scifort_complex_logsumexp_signed_2d_all_f64( &
        2, &
        3, &
        1, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(decode(signs(1:2*size(cse))) == cse))
    call logsumexp_signed(zm,1,re,cse,b=cbm)
    call scifort_complex_logsumexp_signed_2d_columns_f64( &
        2, &
        3, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(decode(signs(1:2*size(cse))) == cse))
    call logsumexp_signed(zm,2,re,cse,b=cbm)
    call scifort_complex_logsumexp_signed_2d_rows_f64( &
        2, &
        3, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
        1, &
        logs, &
        signs, &
        status)
    call check(status == 0)
    call check(all(logs(1:size(re)) == re))
    call check(all(decode(signs(1:2*size(cse))) == cse))
    ce=softmax(z)
    call scifort_complex_softmax_1d_f64( &
        2, &
        pairs(z), &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    cm=softmax(zm,1)
    ce=reshape(cm,[6])
    call scifort_complex_softmax_2d_f64( &
        2, &
        3, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    ce=log_softmax(z)
    call scifort_complex_log_softmax_1d_f64( &
        2, &
        pairs(z), &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    cm=log_softmax(zm,1)
    ce=reshape(cm,[6])
    call scifort_complex_log_softmax_2d_f64( &
        2, &
        3, &
        reshape(pairs(reshape(zm,[6])),[2,2,3]), &
        1, &
        out, &
        status)
    call check(status == 0)
    call check(all(decode(out(1:2*size(ce))) == ce))
    block
        integer :: mode, dims(2), nd, nr, nc
        real(dp), allocatable :: expected(:,:), expected_sign(:,:)
        complex(dp), allocatable :: complex_expected(:,:), complex_sign(:,:)
        do mode=0,3
            dims=0
            nd=0
            if (btest(mode,0)) then
                nd=nd+1
                dims(nd)=1
            end if
            if (btest(mode,1)) then
                nd=nd+1
                dims(nd)=2
            end if
            expected=logsumexp_keepdims(m,dims(:nd),b=bm)
            nr=size(expected,1)
            nc=size(expected,2)
            call scifort_logsumexp_keepdims_2d_f64( &
                2, &
                3, &
                nd, &
                nr, &
                nc, &
                m, &
                bm, &
                1, &
                dims(:nd), &
                out, &
                status)
            call check(status == 0)
            call check(all(out(:nr*nc) == reshape(expected,[nr*nc])))
            call logsumexp_signed_keepdims(m,dims(:nd),expected,expected_sign,b=bm)
            nr=size(expected,1)
            nc=size(expected,2)
            call scifort_logsumexp_signed_keepdims_2d_f64( &
                2, &
                3, &
                nd, &
                nr, &
                nc, &
                m, &
                bm, &
                1, &
                dims(:nd), &
                logs, &
                out, &
                status)
            call check(status == 0)
            call check(all(logs(:nr*nc) == reshape(expected,[nr*nc])))
            call check(all(out(:nr*nc) == reshape(expected_sign,[nr*nc])))
            expected=softmax(m,dims(:nd))
            nr=size(expected,1)
            nc=size(expected,2)
            call scifort_softmax_axes_2d_f64( &
                2, &
                3, &
                nd, &
                m, &
                dims(:nd), &
                out, &
                status)
            call check(status == 0)
            call check(all(out(:nr*nc) == reshape(expected,[nr*nc])))
            expected=log_softmax(m,dims(:nd))
            nr=size(expected,1)
            nc=size(expected,2)
            call scifort_log_softmax_axes_2d_f64( &
                2, &
                3, &
                nd, &
                m, &
                dims(:nd), &
                out, &
                status)
            call check(status == 0)
            call check(all(out(:nr*nc) == reshape(expected,[nr*nc])))
            complex_expected=logsumexp_keepdims(zm,dims(:nd),b=cbm)
            nr=size(complex_expected,1)
            nc=size(complex_expected,2)
            call scifort_complex_logsumexp_keepdims_2d_f64( &
                2, &
                3, &
                nd, &
                nr, &
                nc, &
                reshape(pairs(reshape(zm,[6])),[2,2,3]), &
                reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
                1, &
                dims(:nd), &
                out, &
                status)
            call check(status == 0)
            call check(all(decode(out(:2*nr*nc)) == reshape(complex_expected,[nr*nc])))
            call logsumexp_signed_keepdims(zm,dims(:nd),expected,complex_sign,b=cbm)
            nr=size(expected,1)
            nc=size(expected,2)
            call scifort_complex_logsumexp_signed_keepdims_2d_f64( &
                2, &
                3, &
                nd, &
                nr, &
                nc, &
                reshape(pairs(reshape(zm,[6])),[2,2,3]), &
                reshape(pairs(reshape(cbm,[6])),[2,2,3]), &
                1, &
                dims(:nd), &
                logs, &
                out, &
                status)
            call check(status == 0)
            call check(all(logs(:nr*nc) == reshape(expected,[nr*nc])))
            call check(all(decode(out(:2*nr*nc)) == reshape(complex_sign,[nr*nc])))
            complex_expected=softmax(zm,dims(:nd))
            nr=size(complex_expected,1)
            nc=size(complex_expected,2)
            call scifort_complex_softmax_axes_2d_f64( &
                2, &
                3, &
                nd, &
                reshape(pairs(reshape(zm,[6])),[2,2,3]), &
                dims(:nd), &
                out, &
                status)
            call check(status == 0)
            call check(all(decode(out(:2*nr*nc)) == reshape(complex_expected,[nr*nc])))
            complex_expected=log_softmax(zm,dims(:nd))
            nr=size(complex_expected,1)
            nc=size(complex_expected,2)
            call scifort_complex_log_softmax_axes_2d_f64( &
                2, &
                3, &
                nd, &
                reshape(pairs(reshape(zm,[6])),[2,2,3]), &
                dims(:nd), &
                out, &
                status)
            call check(status == 0)
            call check(all(decode(out(:2*nr*nc)) == reshape(complex_expected,[nr*nc])))
        end do
    end block
    block
        real(dp) :: data(2,2,3), weights(2,2,3)
        complex(dp) :: zdata(2,2,3), zweights(2,2,3)
        real(dp) :: result(24), log_result(12)
        real(dp), allocatable :: expected(:,:,:), expected_sign(:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:), zsign(:,:,:)
        integer :: dims(3), extents(3), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,12)],[2,2,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,7
            nd=0
            do i=1,3
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    reshape(pairs(reshape(zdata,[12])),[2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[12])),[2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    reshape(pairs(reshape(zdata,[12])),[2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[12])),[2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[12])),[2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_3d_f64( &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[12])),[2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,2,2,3), weights(2,2,2,3)
        complex(dp) :: zdata(2,2,2,3), zweights(2,2,2,3)
        real(dp) :: result(48), log_result(24)
        real(dp), allocatable :: expected(:,:,:,:), expected_sign(:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:), zsign(:,:,:,:)
        integer :: dims(4), extents(4), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,24)],[2,2,2,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,15
            nd=0
            do i=1,4
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    reshape(pairs(reshape(zdata,[24])),[2,2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[24])),[2,2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    reshape(pairs(reshape(zdata,[24])),[2,2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[24])),[2,2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[24])),[2,2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_4d_f64( &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[24])),[2,2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,2,2,2,3), weights(2,2,2,2,3)
        complex(dp) :: zdata(2,2,2,2,3), zweights(2,2,2,2,3)
        real(dp) :: result(96), log_result(48)
        real(dp), allocatable :: expected(:,:,:,:,:), expected_sign(:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:), zsign(:,:,:,:,:)
        integer :: dims(5), extents(5), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,48)],[2,2,2,2,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,31
            nd=0
            do i=1,5
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    reshape(pairs(reshape(zdata,[48])),[2,2,2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[48])),[2,2,2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    reshape(pairs(reshape(zdata,[48])),[2,2,2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[48])),[2,2,2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[48])),[2,2,2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_5d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[48])),[2,2,2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,2,2,2,2,3), weights(2,2,2,2,2,3)
        complex(dp) :: zdata(2,2,2,2,2,3), zweights(2,2,2,2,2,3)
        real(dp) :: result(192), log_result(96)
        real(dp), allocatable :: expected(:,:,:,:,:,:), expected_sign(:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:), zsign(:,:,:,:,:,:)
        integer :: dims(6), extents(6), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,96)],[2,2,2,2,2,3])
        weights=1.0_dp
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.0_dp,kind=dp)
        do mode=0,63
            nd=0
            do i=1,6
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                expected=logsumexp_keepdims(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_real_identity(result(:total), reshape(expected,[total]))
                else
                call check(all(result(:total)==reshape(expected,[total])))
                end if
                call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_real_identity(log_result(:total), reshape(expected,[total]))
                else
                call check(all(log_result(:total)==reshape(expected,[total])))
                end if
                if (weighted==1) then
                    call check_real_identity(result(:total), reshape(expected_sign,[total]))
                else
                call check(all(result(:total)==reshape(expected_sign,[total])))
                end if
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_real_identity(result(:total), reshape(expected,[total]))
                else
                call check(all(result(:total)==reshape(expected,[total])))
                end if
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_real_identity(result(:total), reshape(expected,[total]))
                else
                call check(all(result(:total)==reshape(expected,[total])))
                end if
                zexpected=logsumexp_keepdims(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    reshape(pairs(reshape(zdata,[96])),[2,2,2,2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[96])),[2,2,2,2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_complex_identity(decode(result(:2*total)), reshape(zexpected,[total]))
                else
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                end if
                call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    reshape(pairs(reshape(zdata,[96])),[2,2,2,2,2,2,3]), &
                    reshape(pairs(reshape(zweights,[96])),[2,2,2,2,2,2,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_real_identity(log_result(:total), reshape(expected,[total]))
                else
                call check(all(log_result(:total)==reshape(expected,[total])))
                end if
                if (weighted==1) then
                    call check_complex_identity(decode(result(:2*total)), reshape(zsign,[total]))
                else
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                end if
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[96])),[2,2,2,2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_complex_identity(decode(result(:2*total)), reshape(zexpected,[total]))
                else
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                end if
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_6d_f64( &
                    2, &
                    2, &
                    2, &
                    2, &
                    2, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[96])),[2,2,2,2,2,2,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                if (weighted==1) then
                    call check_complex_identity(decode(result(:2*total)), reshape(zexpected,[total]))
                else
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                end if
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,3), weights(2,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,3), zweights(2,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:)
        integer :: dims(7), extents(7), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,127
            nd=0
            do i=1,7
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_7d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:)
        integer :: dims(8), extents(8), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,255
            nd=0
            do i=1,8
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_8d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:,:)
        integer :: dims(9), extents(9), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,511
            nd=0
            do i=1,9
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_9d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:,:,:)
        integer :: dims(10), extents(10), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,1023
            nd=0
            do i=1,10
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_10d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:,:,:,:)
        integer :: dims(11), extents(11), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,2047
            if (mode/=0 .and. mode/=2047 .and. &
                popcnt(mode)/=1 .and. popcnt(mode)/=10 .and. &
                mode/=1365) cycle
            nd=0
            do i=1,11
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_11d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:,:,:,:,:)
        integer :: dims(12), extents(12), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,4095
            if (mode/=0 .and. mode/=4095 .and. &
                popcnt(mode)/=1 .and. popcnt(mode)/=11 .and. &
                mode/=1365) cycle
            nd=0
            do i=1,12
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_12d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:,:,:,:,:,:)
        integer :: dims(13), extents(13), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,8191
            if (mode/=0 .and. mode/=8191 .and. &
                popcnt(mode)/=1 .and. popcnt(mode)/=12 .and. &
                mode/=5461) cycle
            nd=0
            do i=1,13
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_13d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:,:,:,:,:,:,:)
        integer :: dims(14), extents(14), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,16383
            if (mode/=0 .and. mode/=16383 .and. &
                popcnt(mode)/=1 .and. popcnt(mode)/=13 .and. &
                mode/=5461) cycle
            nd=0
            do i=1,14
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    reshape(pairs(reshape(zweights,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_14d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[2,2,1,1,1,1,1,1,1,1,1,1,1,1,3]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    block
        real(dp) :: data(2,1,1,1,1,1,1,1,1,1,1,1,1,1,3), weights(2,1,1,1,1,1,1,1,1,1,1,1,1,1,3)
        complex(dp) :: zdata(2,1,1,1,1,1,1,1,1,1,1,1,1,1,3), zweights(2,1,1,1,1,1,1,1,1,1,1,1,1,1,3)
        real(dp) :: result(12), log_result(6)
        real(dp), allocatable :: expected(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:), expected_sign(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:)
        complex(dp), allocatable :: zexpected(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:), zsign(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:)
        integer :: dims(15), extents(15), mode, nd, i, weighted, total
        data=reshape([(0.1_dp*i,i=1,6)],[2,1,1,1,1,1,1,1,1,1,1,1,1,1,3])
        weights=1.0_dp+0.1_dp*data
        zdata=cmplx(data,0.2_dp*data,kind=dp)
        zweights=cmplx(weights,0.1_dp*weights,kind=dp)
        do mode=0,32767
            if (mode/=0 .and. mode/=32767 .and. &
                popcnt(mode)/=1 .and. popcnt(mode)/=14 .and. &
                mode/=21845) cycle
            nd=0
            do i=1,15
                if (btest(mode,i-1)) then
                    nd=nd+1
                    dims(nd)=i
                end if
            end do
            do weighted=0,1
                if (weighted==1) then
                    expected=logsumexp_keepdims(data,dims(:nd),b=weights)
                else
                    expected=logsumexp_keepdims(data,dims(:nd))
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_keepdims_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    extents(15), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign,b=weights)
                else
                    call logsumexp_signed_keepdims(data,dims(:nd),expected,expected_sign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_logsumexp_signed_keepdims_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    extents(15), &
                    data, &
                    weights, &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(result(:total)==reshape(expected_sign,[total])))
                expected=softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_softmax_axes_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                expected=log_softmax(data,dims(:nd))
                extents=shape(expected)
                total=size(expected)
                call scifort_log_softmax_axes_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    data, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(result(:total)==reshape(expected,[total])))
                if (weighted==1) then
                    zexpected=logsumexp_keepdims(zdata,dims(:nd),b=zweights)
                else
                    zexpected=logsumexp_keepdims(zdata,dims(:nd))
                end if
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_logsumexp_keepdims_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    extents(15), &
                    reshape(pairs(reshape(zdata,[6])),[12]), &
                    reshape(pairs(reshape(zweights,[6])),[12]), &
                    weighted, &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                if (weighted==1) then
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign,b=zweights)
                else
                    call logsumexp_signed_keepdims(zdata,dims(:nd),expected,zsign)
                end if
                extents=shape(expected)
                total=size(expected)
                call scifort_complex_logsumexp_signed_keepdims_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    extents(1), &
                    extents(2), &
                    extents(3), &
                    extents(4), &
                    extents(5), &
                    extents(6), &
                    extents(7), &
                    extents(8), &
                    extents(9), &
                    extents(10), &
                    extents(11), &
                    extents(12), &
                    extents(13), &
                    extents(14), &
                    extents(15), &
                    reshape(pairs(reshape(zdata,[6])),[12]), &
                    reshape(pairs(reshape(zweights,[6])),[12]), &
                    weighted, &
                    dims(:nd), &
                    log_result, &
                    result, &
                    status)
                call check(status==0)
                call check(all(log_result(:total)==reshape(expected,[total])))
                call check(all(decode(result(:2*total))==reshape(zsign,[total])))
                zexpected=softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_softmax_axes_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[12]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
                zexpected=log_softmax(zdata,dims(:nd))
                extents=shape(zexpected)
                total=size(zexpected)
                call scifort_complex_log_softmax_axes_15d_f64( &
                    2, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    1, &
                    3, &
                    nd, &
                    reshape(pairs(reshape(zdata,[6])),[12]), &
                    dims(:nd), &
                    result, &
                    status)
                call check(status==0)
                call check(all(decode(result(:2*total))==reshape(zexpected,[total])))
            end do
        end do
    end block
    print '(a)', 'test_lambert_reductions_c_api: PASS'
contains
    subroutine check_real_identity(a, b)
        !! n=size(a)>=0; size(b)=n. Compare a unit-weight identity, not transport bits.
        real(dp), intent(in) :: a(:) !! shape (n); C adapter results
        real(dp), intent(in) :: b(:) !! shape (n); unweighted native reference
        call check(all(abs(a-b) <= 32.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(b))))
    end subroutine check_real_identity
    subroutine check_complex_identity(a, b)
        !! n=size(a)>=0; size(b)=n. Compare a unit-weight identity, not transport bits.
        complex(dp), intent(in) :: a(:) !! shape (n); C adapter results
        complex(dp), intent(in) :: b(:) !! shape (n); unweighted native reference
        call check(all(abs(a-b) <= 32.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(b))))
    end subroutine check_complex_identity
    subroutine check(condition)
        logical, intent(in) :: condition !! required assertion
        if (.not. condition) error stop 'native/C Lambert or reduction disagreement'
    end subroutine check
    pure function pairs(v) result(a)
        complex(dp), intent(in) :: v(:) !! complex inputs; any length
        real(dp) :: a(2,size(v))
        a(1,:)=real(v,dp)
        a(2,:)=aimag(v)
    end function pairs
    pure function decode(a) result(v)
        !! n=size(a)/2; the component array must have even length.
        real(dp), intent(in) :: a(:) !! shape (2*n); interleaved components
        complex(dp) :: v(size(a)/2)
        v=cmplx(a(1::2),a(2::2),kind=dp)
    end function decode
end program test_lambert_reductions_c_api
