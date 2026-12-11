! SPDX-License-Identifier: MIT
program factor_edit_native_agreement
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_ldl, only: ldl
    use scifort_linalg_rq, only: rq,rq_r
    use scifort_linalg_qr_updates, only: qr_update,qr_insert,qr_delete
    use scifort_c_api_generated_ldl_real, only: &
        scifort_ldl_real_ldl
    use scifort_c_api_generated_rq_real, only: &
        scifort_rq_real_rq
    use scifort_c_api_generated_rq_real, only: &
        scifort_rq_real_rq_r
    use scifort_c_api_generated_rq_real_batch, only: &
        scifort_rq_real_batch_rq
    use scifort_c_api_generated_rq_real_batch, only: &
        scifort_rq_real_batch_rq_r
    use scifort_c_api_generated_qr_edit_real_vector, only: &
        scifort_qr_edit_real_vector_qr_update
    use scifort_c_api_generated_qr_edit_real_vector, only: &
        scifort_qr_edit_real_vector_qr_insert
    use scifort_c_api_generated_qr_edit_real_vector, only: &
        scifort_qr_edit_real_vector_qr_delete
    use scifort_c_api_generated_qr_edit_real_matrix, only: &
        scifort_qr_edit_real_matrix_qr_update
    use scifort_c_api_generated_qr_edit_real_matrix, only: &
        scifort_qr_edit_real_matrix_qr_insert
    use scifort_c_api_generated_ldl_complex, only: &
        scifort_ldl_complex_ldl
    use scifort_c_api_generated_rq_complex, only: &
        scifort_rq_complex_rq
    use scifort_c_api_generated_rq_complex, only: &
        scifort_rq_complex_rq_r
    use scifort_c_api_generated_rq_complex_batch, only: &
        scifort_rq_complex_batch_rq
    use scifort_c_api_generated_rq_complex_batch, only: &
        scifort_rq_complex_batch_rq_r
    use scifort_c_api_generated_qr_edit_complex_vector, only: &
        scifort_qr_edit_complex_vector_qr_update
    use scifort_c_api_generated_qr_edit_complex_vector, only: &
        scifort_qr_edit_complex_vector_qr_insert
    use scifort_c_api_generated_qr_edit_complex_vector, only: &
        scifort_qr_edit_complex_vector_qr_delete
    use scifort_c_api_generated_qr_edit_complex_matrix, only: &
        scifort_qr_edit_complex_matrix_qr_update
    use scifort_c_api_generated_qr_edit_complex_matrix, only: &
        scifort_qr_edit_complex_matrix_qr_insert
    implicit none
    block
        ! ldl_real.ldl
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_a(n,n)
        real(c_double) :: c_a(n,n)
        real(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(n,n)
        real(dp) :: n_d(n,n)
        real(c_double) :: c_d(n,n)
        integer :: n_perm(n)
        integer(c_int) :: c_perm(n)
        n_a=reshape([ &
            0._dp, &
            1._dp, &
            1._dp, &
            0._dp &
            ],shape(n_a))
        c_a=n_a
        call ldl( &
            a=n_a, &
            lu=n_lu, &
            d=n_d, &
            perm=n_perm, &
            status=status, &
            lower=.true.)
        if(status/=0) error stop 1
        call scifort_ldl_real_ldl( &
            n=int(n,c_int), &
            a=c_a, &
            lu=c_lu, &
            d=c_d, &
            perm=c_perm, &
            status=status, &
            lower=1_c_int)
        if(status/=0) error stop 2
        if(any(n_lu/=c_lu)) error stop 3
        if(any(n_d/=c_d)) error stop 3
        if(any(n_perm/=c_perm)) error stop 3
    end block
    block
        ! rq_real.rq
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer, parameter :: nq=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        real(dp) :: n_r(m,nq)
        real(c_double) :: c_r(m,nq)
        real(dp) :: n_q(nq,n)
        real(c_double) :: c_q(nq,n)
        n_a=reshape([ &
            1._dp, &
            4._dp, &
            2._dp, &
            2._dp, &
            3._dp, &
            1._dp &
            ],shape(n_a))
        c_a=n_a
        call rq( &
            a=n_a, &
            r=n_r, &
            q=n_q, &
            status=status, &
            mode='economic', &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_real_rq( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nq=int(nq,c_int), &
            a=c_a, &
            r=c_r, &
            q=c_q, &
            status=status, &
            mode=1_c_int, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=c_r)) error stop 3
        if(any(n_q/=c_q)) error stop 3
    end block
    block
        ! rq_real.rq_r
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        real(dp) :: n_r(m,n)
        real(c_double) :: c_r(m,n)
        n_a=reshape([ &
            1._dp, &
            4._dp, &
            2._dp, &
            2._dp, &
            3._dp, &
            1._dp &
            ],shape(n_a))
        c_a=n_a
        call rq_r( &
            a=n_a, &
            r=n_r, &
            status=status, &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_real_rq_r( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            r=c_r, &
            status=status, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=c_r)) error stop 3
    end block
    block
        ! rq_real_batch.rq
        integer, parameter :: batch=2
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer, parameter :: nq=2
        integer(c_int) :: status
        real(dp) :: n_a(batch,m,n)
        real(c_double) :: c_a(batch,m,n)
        real(dp) :: n_r(batch,m,nq)
        real(c_double) :: c_r(batch,m,nq)
        real(dp) :: n_q(batch,nq,n)
        real(c_double) :: c_q(batch,nq,n)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            4._dp, &
            8._dp, &
            2._dp, &
            4._dp, &
            2._dp, &
            4._dp, &
            3._dp, &
            6._dp, &
            1._dp, &
            2._dp &
            ],shape(n_a))
        c_a=n_a
        call rq( &
            a=n_a, &
            r=n_r, &
            q=n_q, &
            status=status, &
            mode='economic', &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_real_batch_rq( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nq=int(nq,c_int), &
            a=c_a, &
            r=c_r, &
            q=c_q, &
            status=status, &
            mode=1_c_int, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=c_r)) error stop 3
        if(any(n_q/=c_q)) error stop 3
    end block
    block
        ! rq_real_batch.rq_r
        integer, parameter :: batch=2
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(batch,m,n)
        real(c_double) :: c_a(batch,m,n)
        real(dp) :: n_r(batch,m,n)
        real(c_double) :: c_r(batch,m,n)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            4._dp, &
            8._dp, &
            2._dp, &
            4._dp, &
            2._dp, &
            4._dp, &
            3._dp, &
            6._dp, &
            1._dp, &
            2._dp &
            ],shape(n_a))
        c_a=n_a
        call rq_r( &
            a=n_a, &
            r=n_r, &
            status=status, &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_real_batch_rq_r( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            r=c_r, &
            status=status, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=c_r)) error stop 3
    end block
    block
        ! qr_edit_real_vector.qr_update
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_q(m,h)
        real(c_double) :: c_q(m,h)
        real(dp) :: n_r(h,n)
        real(c_double) :: c_r(h,n)
        real(dp) :: n_u(m)
        real(c_double) :: c_u(m)
        real(dp) :: n_v(n)
        real(c_double) :: c_v(n)
        real(dp) :: n_qnew(m,h)
        real(c_double) :: c_qnew(m,h)
        real(dp) :: n_rnew(h,n)
        real(c_double) :: c_rnew(h,n)
        n_q=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            0._dp &
            ],shape(n_q))
        c_q=n_q
        n_r=reshape([ &
            2._dp, &
            0._dp, &
            1._dp, &
            3._dp &
            ],shape(n_r))
        c_r=n_r
        n_u=reshape([ &
            0.10000000000000001_dp, &
            0.20000000000000001_dp, &
            0.29999999999999999_dp &
            ],shape(n_u))
        c_u=n_u
        n_v=reshape([ &
            0.20000000000000001_dp, &
            -0.10000000000000001_dp &
            ],shape(n_v))
        c_v=n_v
        call qr_update( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            v=n_v, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status)
        if(status/=0) error stop 1
        call scifort_qr_edit_real_vector_qr_update( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            v=c_v, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_qnew/=c_qnew)) error stop 3
        if(any(n_rnew/=c_rnew)) error stop 3
    end block
    block
        ! qr_edit_real_vector.qr_insert
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: length=3
        integer, parameter :: mnew=3
        integer, parameter :: hnew=3
        integer, parameter :: nnew=3
        integer(c_int) :: status
        real(dp) :: n_q(m,h)
        real(c_double) :: c_q(m,h)
        real(dp) :: n_r(h,n)
        real(c_double) :: c_r(h,n)
        real(dp) :: n_u(length)
        real(c_double) :: c_u(length)
        real(dp) :: n_qnew(mnew,hnew)
        real(c_double) :: c_qnew(mnew,hnew)
        real(dp) :: n_rnew(hnew,nnew)
        real(c_double) :: c_rnew(hnew,nnew)
        n_q=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            0._dp &
            ],shape(n_q))
        c_q=n_q
        n_r=reshape([ &
            2._dp, &
            0._dp, &
            1._dp, &
            3._dp &
            ],shape(n_r))
        c_r=n_r
        n_u=reshape([ &
            0.10000000000000001_dp, &
            0.20000000000000001_dp, &
            0.29999999999999999_dp &
            ],shape(n_u))
        c_u=n_u
        call qr_insert( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            k=2, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status, &
            which='col')
        if(status/=0) error stop 1
        call scifort_qr_edit_real_vector_qr_insert( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            length=int(length,c_int), &
            mnew=int(mnew,c_int), &
            hnew=int(hnew,c_int), &
            nnew=int(nnew,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            k=2_c_int, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status, &
            which=1_c_int)
        if(status/=0) error stop 2
        if(any(n_qnew/=c_qnew)) error stop 3
        if(any(n_rnew/=c_rnew)) error stop 3
    end block
    block
        ! qr_edit_real_vector.qr_delete
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: mnew=2
        integer, parameter :: hnew=2
        integer, parameter :: nnew=2
        integer(c_int) :: status
        real(dp) :: n_q(m,h)
        real(c_double) :: c_q(m,h)
        real(dp) :: n_r(h,n)
        real(c_double) :: c_r(h,n)
        real(dp) :: n_qnew(mnew,hnew)
        real(c_double) :: c_qnew(mnew,hnew)
        real(dp) :: n_rnew(hnew,nnew)
        real(c_double) :: c_rnew(hnew,nnew)
        n_q=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            0._dp &
            ],shape(n_q))
        c_q=n_q
        n_r=reshape([ &
            2._dp, &
            0._dp, &
            1._dp, &
            3._dp &
            ],shape(n_r))
        c_r=n_r
        call qr_delete( &
            q=n_q, &
            r=n_r, &
            k=2, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status, &
            which='row')
        if(status/=0) error stop 1
        call scifort_qr_edit_real_vector_qr_delete( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            mnew=int(mnew,c_int), &
            hnew=int(hnew,c_int), &
            nnew=int(nnew,c_int), &
            q=c_q, &
            r=c_r, &
            k=2_c_int, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status, &
            has_p=0_c_int, &
            p=0_c_int, &
            which=0_c_int)
        if(status/=0) error stop 2
        if(any(n_qnew/=c_qnew)) error stop 3
        if(any(n_rnew/=c_rnew)) error stop 3
    end block
    block
        ! qr_edit_real_matrix.qr_update
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: rank=2
        integer(c_int) :: status
        real(dp) :: n_q(m,h)
        real(c_double) :: c_q(m,h)
        real(dp) :: n_r(h,n)
        real(c_double) :: c_r(h,n)
        real(dp) :: n_u(m,rank)
        real(c_double) :: c_u(m,rank)
        real(dp) :: n_v(n,rank)
        real(c_double) :: c_v(n,rank)
        real(dp) :: n_qnew(m,h)
        real(c_double) :: c_qnew(m,h)
        real(dp) :: n_rnew(h,n)
        real(c_double) :: c_rnew(h,n)
        n_q=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            0._dp &
            ],shape(n_q))
        c_q=n_q
        n_r=reshape([ &
            2._dp, &
            0._dp, &
            1._dp, &
            3._dp &
            ],shape(n_r))
        c_r=n_r
        n_u=reshape([ &
            0.10000000000000001_dp, &
            0.20000000000000001_dp, &
            0.29999999999999999_dp, &
            0.29999999999999999_dp, &
            -0.20000000000000001_dp, &
            0.10000000000000001_dp &
            ],shape(n_u))
        c_u=n_u
        n_v=reshape([ &
            0.20000000000000001_dp, &
            -0.10000000000000001_dp, &
            0.10000000000000001_dp, &
            0.20000000000000001_dp &
            ],shape(n_v))
        c_v=n_v
        call qr_update( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            v=n_v, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status)
        if(status/=0) error stop 1
        call scifort_qr_edit_real_matrix_qr_update( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            rank=int(rank,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            v=c_v, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_qnew/=c_qnew)) error stop 3
        if(any(n_rnew/=c_rnew)) error stop 3
    end block
    block
        ! qr_edit_real_matrix.qr_insert
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: urows=3
        integer, parameter :: ucols=2
        integer, parameter :: mnew=3
        integer, parameter :: hnew=3
        integer, parameter :: nnew=4
        integer(c_int) :: status
        real(dp) :: n_q(m,h)
        real(c_double) :: c_q(m,h)
        real(dp) :: n_r(h,n)
        real(c_double) :: c_r(h,n)
        real(dp) :: n_u(urows,ucols)
        real(c_double) :: c_u(urows,ucols)
        real(dp) :: n_qnew(mnew,hnew)
        real(c_double) :: c_qnew(mnew,hnew)
        real(dp) :: n_rnew(hnew,nnew)
        real(c_double) :: c_rnew(hnew,nnew)
        n_q=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            0._dp &
            ],shape(n_q))
        c_q=n_q
        n_r=reshape([ &
            2._dp, &
            0._dp, &
            1._dp, &
            3._dp &
            ],shape(n_r))
        c_r=n_r
        n_u=reshape([ &
            0.10000000000000001_dp, &
            0.20000000000000001_dp, &
            0.29999999999999999_dp, &
            0.29999999999999999_dp, &
            -0.20000000000000001_dp, &
            0.10000000000000001_dp &
            ],shape(n_u))
        c_u=n_u
        call qr_insert( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            k=2, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status, &
            which='col')
        if(status/=0) error stop 1
        call scifort_qr_edit_real_matrix_qr_insert( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            urows=int(urows,c_int), &
            ucols=int(ucols,c_int), &
            mnew=int(mnew,c_int), &
            hnew=int(hnew,c_int), &
            nnew=int(nnew,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            k=2_c_int, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status, &
            which=1_c_int)
        if(status/=0) error stop 2
        if(any(n_qnew/=c_qnew)) error stop 3
        if(any(n_rnew/=c_rnew)) error stop 3
    end block
    block
        ! ldl_complex.ldl
        integer, parameter :: n=2
        integer(c_int) :: status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(2,n,n)
        complex(dp) :: n_d(n,n)
        real(c_double) :: c_d(2,n,n)
        integer :: n_perm(n)
        integer(c_int) :: c_perm(n)
        n_a=reshape([ &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,-1._dp,dp), &
            cmplx(1._dp,1._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call ldl( &
            a=n_a, &
            lu=n_lu, &
            d=n_d, &
            perm=n_perm, &
            status=status, &
            lower=.true., &
            hermitian=.true.)
        if(status/=0) error stop 1
        call scifort_ldl_complex_ldl( &
            n=int(n,c_int), &
            a=c_a, &
            lu=c_lu, &
            d=c_d, &
            perm=c_perm, &
            status=status, &
            lower=1_c_int, &
            hermitian=1_c_int)
        if(status/=0) error stop 2
        if(any(n_lu/=cmplx(c_lu(1,:,:),c_lu(2,:,:),dp))) error stop 3
        if(any(n_d/=cmplx(c_d(1,:,:),c_d(2,:,:),dp))) error stop 3
        if(any(n_perm/=c_perm)) error stop 3
    end block
    block
        ! rq_complex.rq
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer, parameter :: nq=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_r(m,nq)
        real(c_double) :: c_r(2,m,nq)
        complex(dp) :: n_q(nq,n)
        real(c_double) :: c_q(2,nq,n)
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(4._dp,0.40000000000000002_dp,dp), &
            cmplx(2._dp,-0.29999999999999999_dp,dp), &
            cmplx(2._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0.10000000000000001_dp,dp), &
            cmplx(1._dp,-0.10000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call rq( &
            a=n_a, &
            r=n_r, &
            q=n_q, &
            status=status, &
            mode='economic', &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_complex_rq( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nq=int(nq,c_int), &
            a=c_a, &
            r=c_r, &
            q=c_q, &
            status=status, &
            mode=1_c_int, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
        if(any(n_q/=cmplx(c_q(1,:,:),c_q(2,:,:),dp))) error stop 3
    end block
    block
        ! rq_complex.rq_r
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_r(m,n)
        real(c_double) :: c_r(2,m,n)
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(4._dp,0.40000000000000002_dp,dp), &
            cmplx(2._dp,-0.29999999999999999_dp,dp), &
            cmplx(2._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0.10000000000000001_dp,dp), &
            cmplx(1._dp,-0.10000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call rq_r( &
            a=n_a, &
            r=n_r, &
            status=status, &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_complex_rq_r( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            r=c_r, &
            status=status, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
    end block
    block
        ! rq_complex_batch.rq
        integer, parameter :: batch=2
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer, parameter :: nq=2
        integer(c_int) :: status
        complex(dp) :: n_a(batch,m,n)
        real(c_double) :: c_a(2,batch,m,n)
        complex(dp) :: n_r(batch,m,nq)
        real(c_double) :: c_r(2,batch,m,nq)
        complex(dp) :: n_q(batch,nq,n)
        real(c_double) :: c_q(2,batch,nq,n)
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.40000000000000002_dp,dp), &
            cmplx(4._dp,0.40000000000000002_dp,dp), &
            cmplx(8._dp,0.80000000000000004_dp,dp), &
            cmplx(2._dp,-0.29999999999999999_dp,dp), &
            cmplx(4._dp,-0.59999999999999998_dp,dp), &
            cmplx(2._dp,0.20000000000000001_dp,dp), &
            cmplx(4._dp,0.40000000000000002_dp,dp), &
            cmplx(3._dp,0.10000000000000001_dp,dp), &
            cmplx(6._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,-0.10000000000000001_dp,dp), &
            cmplx(2._dp,-0.20000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        call rq( &
            a=n_a, &
            r=n_r, &
            q=n_q, &
            status=status, &
            mode='economic', &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_complex_batch_rq( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nq=int(nq,c_int), &
            a=c_a, &
            r=c_r, &
            q=c_q, &
            status=status, &
            mode=1_c_int, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=cmplx(c_r(1,:,:,:),c_r(2,:,:,:),dp))) error stop 3
        if(any(n_q/=cmplx(c_q(1,:,:,:),c_q(2,:,:,:),dp))) error stop 3
    end block
    block
        ! rq_complex_batch.rq_r
        integer, parameter :: batch=2
        integer, parameter :: m=2
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(batch,m,n)
        real(c_double) :: c_a(2,batch,m,n)
        complex(dp) :: n_r(batch,m,n)
        real(c_double) :: c_r(2,batch,m,n)
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.40000000000000002_dp,dp), &
            cmplx(4._dp,0.40000000000000002_dp,dp), &
            cmplx(8._dp,0.80000000000000004_dp,dp), &
            cmplx(2._dp,-0.29999999999999999_dp,dp), &
            cmplx(4._dp,-0.59999999999999998_dp,dp), &
            cmplx(2._dp,0.20000000000000001_dp,dp), &
            cmplx(4._dp,0.40000000000000002_dp,dp), &
            cmplx(3._dp,0.10000000000000001_dp,dp), &
            cmplx(6._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,-0.10000000000000001_dp,dp), &
            cmplx(2._dp,-0.20000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        call rq_r( &
            a=n_a, &
            r=n_r, &
            status=status, &
            check_finite=.true.)
        if(status/=0) error stop 1
        call scifort_rq_complex_batch_rq_r( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            r=c_r, &
            status=status, &
            check_finite=1_c_int)
        if(status/=0) error stop 2
        if(any(n_r/=cmplx(c_r(1,:,:,:),c_r(2,:,:,:),dp))) error stop 3
    end block
    block
        ! qr_edit_complex_vector.qr_update
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer(c_int) :: status
        complex(dp) :: n_q(m,h)
        real(c_double) :: c_q(2,m,h)
        complex(dp) :: n_r(h,n)
        real(c_double) :: c_r(2,h,n)
        complex(dp) :: n_u(m)
        real(c_double) :: c_u(2,m)
        complex(dp) :: n_v(n)
        real(c_double) :: c_v(2,n)
        complex(dp) :: n_qnew(m,h)
        real(c_double) :: c_qnew(2,m,h)
        complex(dp) :: n_rnew(h,n)
        real(c_double) :: c_rnew(2,h,n)
        n_q=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_q))
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        n_r=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_r))
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        n_u=reshape([ &
            cmplx(0.10000000000000001_dp,0.025000000000000001_dp,dp), &
            cmplx(0.20000000000000001_dp,0.050000000000000003_dp,dp), &
            cmplx(0.29999999999999999_dp,0.074999999999999997_dp,dp) &
            ],shape(n_u))
        c_u(1,:)=real(n_u,dp)
        c_u(2,:)=aimag(n_u)
        n_v=reshape([ &
            cmplx(0.20000000000000001_dp,-0.025000000000000001_dp,dp), &
            cmplx(-0.10000000000000001_dp,0.012500000000000001_dp,dp) &
            ],shape(n_v))
        c_v(1,:)=real(n_v,dp)
        c_v(2,:)=aimag(n_v)
        call qr_update( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            v=n_v, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status)
        if(status/=0) error stop 1
        call scifort_qr_edit_complex_vector_qr_update( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            v=c_v, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_qnew/=cmplx(c_qnew(1,:,:),c_qnew(2,:,:),dp))) error stop 3
        if(any(n_rnew/=cmplx(c_rnew(1,:,:),c_rnew(2,:,:),dp))) error stop 3
    end block
    block
        ! qr_edit_complex_vector.qr_insert
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: length=3
        integer, parameter :: mnew=3
        integer, parameter :: hnew=3
        integer, parameter :: nnew=3
        integer(c_int) :: status
        complex(dp) :: n_q(m,h)
        real(c_double) :: c_q(2,m,h)
        complex(dp) :: n_r(h,n)
        real(c_double) :: c_r(2,h,n)
        complex(dp) :: n_u(length)
        real(c_double) :: c_u(2,length)
        complex(dp) :: n_qnew(mnew,hnew)
        real(c_double) :: c_qnew(2,mnew,hnew)
        complex(dp) :: n_rnew(hnew,nnew)
        real(c_double) :: c_rnew(2,hnew,nnew)
        n_q=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_q))
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        n_r=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_r))
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        n_u=reshape([ &
            cmplx(0.10000000000000001_dp,0.025000000000000001_dp,dp), &
            cmplx(0.20000000000000001_dp,0.050000000000000003_dp,dp), &
            cmplx(0.29999999999999999_dp,0.074999999999999997_dp,dp) &
            ],shape(n_u))
        c_u(1,:)=real(n_u,dp)
        c_u(2,:)=aimag(n_u)
        call qr_insert( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            k=2, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status, &
            which='col')
        if(status/=0) error stop 1
        call scifort_qr_edit_complex_vector_qr_insert( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            length=int(length,c_int), &
            mnew=int(mnew,c_int), &
            hnew=int(hnew,c_int), &
            nnew=int(nnew,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            k=2_c_int, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status, &
            which=1_c_int)
        if(status/=0) error stop 2
        if(any(n_qnew/=cmplx(c_qnew(1,:,:),c_qnew(2,:,:),dp))) error stop 3
        if(any(n_rnew/=cmplx(c_rnew(1,:,:),c_rnew(2,:,:),dp))) error stop 3
    end block
    block
        ! qr_edit_complex_vector.qr_delete
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: mnew=2
        integer, parameter :: hnew=2
        integer, parameter :: nnew=2
        integer(c_int) :: status
        complex(dp) :: n_q(m,h)
        real(c_double) :: c_q(2,m,h)
        complex(dp) :: n_r(h,n)
        real(c_double) :: c_r(2,h,n)
        complex(dp) :: n_qnew(mnew,hnew)
        real(c_double) :: c_qnew(2,mnew,hnew)
        complex(dp) :: n_rnew(hnew,nnew)
        real(c_double) :: c_rnew(2,hnew,nnew)
        n_q=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_q))
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        n_r=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_r))
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        call qr_delete( &
            q=n_q, &
            r=n_r, &
            k=2, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status, &
            which='row')
        if(status/=0) error stop 1
        call scifort_qr_edit_complex_vector_qr_delete( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            mnew=int(mnew,c_int), &
            hnew=int(hnew,c_int), &
            nnew=int(nnew,c_int), &
            q=c_q, &
            r=c_r, &
            k=2_c_int, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status, &
            has_p=0_c_int, &
            p=0_c_int, &
            which=0_c_int)
        if(status/=0) error stop 2
        if(any(n_qnew/=cmplx(c_qnew(1,:,:),c_qnew(2,:,:),dp))) error stop 3
        if(any(n_rnew/=cmplx(c_rnew(1,:,:),c_rnew(2,:,:),dp))) error stop 3
    end block
    block
        ! qr_edit_complex_matrix.qr_update
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: rank=2
        integer(c_int) :: status
        complex(dp) :: n_q(m,h)
        real(c_double) :: c_q(2,m,h)
        complex(dp) :: n_r(h,n)
        real(c_double) :: c_r(2,h,n)
        complex(dp) :: n_u(m,rank)
        real(c_double) :: c_u(2,m,rank)
        complex(dp) :: n_v(n,rank)
        real(c_double) :: c_v(2,n,rank)
        complex(dp) :: n_qnew(m,h)
        real(c_double) :: c_qnew(2,m,h)
        complex(dp) :: n_rnew(h,n)
        real(c_double) :: c_rnew(2,h,n)
        n_q=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_q))
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        n_r=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_r))
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        n_u=reshape([ &
            cmplx(0.10000000000000001_dp,0.025000000000000001_dp,dp), &
            cmplx(0.20000000000000001_dp,0.050000000000000003_dp,dp), &
            cmplx(0.29999999999999999_dp,0.074999999999999997_dp,dp), &
            cmplx(0.29999999999999999_dp,0.074999999999999997_dp,dp), &
            cmplx(-0.20000000000000001_dp,-0.050000000000000003_dp,dp), &
            cmplx(0.10000000000000001_dp,0.025000000000000001_dp,dp) &
            ],shape(n_u))
        c_u(1,:,:)=real(n_u,dp)
        c_u(2,:,:)=aimag(n_u)
        n_v=reshape([ &
            cmplx(0.20000000000000001_dp,-0.025000000000000001_dp,dp), &
            cmplx(-0.10000000000000001_dp,0.012500000000000001_dp,dp), &
            cmplx(0.10000000000000001_dp,-0.012500000000000001_dp,dp), &
            cmplx(0.20000000000000001_dp,-0.025000000000000001_dp,dp) &
            ],shape(n_v))
        c_v(1,:,:)=real(n_v,dp)
        c_v(2,:,:)=aimag(n_v)
        call qr_update( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            v=n_v, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status)
        if(status/=0) error stop 1
        call scifort_qr_edit_complex_matrix_qr_update( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            rank=int(rank,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            v=c_v, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_qnew/=cmplx(c_qnew(1,:,:),c_qnew(2,:,:),dp))) error stop 3
        if(any(n_rnew/=cmplx(c_rnew(1,:,:),c_rnew(2,:,:),dp))) error stop 3
    end block
    block
        ! qr_edit_complex_matrix.qr_insert
        integer, parameter :: m=3
        integer, parameter :: h=2
        integer, parameter :: n=2
        integer, parameter :: urows=3
        integer, parameter :: ucols=2
        integer, parameter :: mnew=3
        integer, parameter :: hnew=3
        integer, parameter :: nnew=4
        integer(c_int) :: status
        complex(dp) :: n_q(m,h)
        real(c_double) :: c_q(2,m,h)
        complex(dp) :: n_r(h,n)
        real(c_double) :: c_r(2,h,n)
        complex(dp) :: n_u(urows,ucols)
        real(c_double) :: c_u(2,urows,ucols)
        complex(dp) :: n_qnew(mnew,hnew)
        real(c_double) :: c_qnew(2,mnew,hnew)
        complex(dp) :: n_rnew(hnew,nnew)
        real(c_double) :: c_rnew(2,hnew,nnew)
        n_q=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_q))
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        n_r=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_r))
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        n_u=reshape([ &
            cmplx(0.10000000000000001_dp,0.025000000000000001_dp,dp), &
            cmplx(0.20000000000000001_dp,0.050000000000000003_dp,dp), &
            cmplx(0.29999999999999999_dp,0.074999999999999997_dp,dp), &
            cmplx(0.29999999999999999_dp,0.074999999999999997_dp,dp), &
            cmplx(-0.20000000000000001_dp,-0.050000000000000003_dp,dp), &
            cmplx(0.10000000000000001_dp,0.025000000000000001_dp,dp) &
            ],shape(n_u))
        c_u(1,:,:)=real(n_u,dp)
        c_u(2,:,:)=aimag(n_u)
        call qr_insert( &
            q=n_q, &
            r=n_r, &
            u=n_u, &
            k=2, &
            qnew=n_qnew, &
            rnew=n_rnew, &
            status=status, &
            which='col')
        if(status/=0) error stop 1
        call scifort_qr_edit_complex_matrix_qr_insert( &
            m=int(m,c_int), &
            h=int(h,c_int), &
            n=int(n,c_int), &
            urows=int(urows,c_int), &
            ucols=int(ucols,c_int), &
            mnew=int(mnew,c_int), &
            hnew=int(hnew,c_int), &
            nnew=int(nnew,c_int), &
            q=c_q, &
            r=c_r, &
            u=c_u, &
            k=2_c_int, &
            qnew=c_qnew, &
            rnew=c_rnew, &
            status=status, &
            which=1_c_int)
        if(status/=0) error stop 2
        if(any(n_qnew/=cmplx(c_qnew(1,:,:),c_qnew(2,:,:),dp))) error stop 3
        if(any(n_rnew/=cmplx(c_rnew(1,:,:),c_rnew(2,:,:),dp))) error stop 3
    end block
    print *, 'Native/C agreement: 20 factor/edit methods'
end program
