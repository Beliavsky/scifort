! SPDX-License-Identifier: MIT
program factor_map_native_agreement
    use iso_c_binding, only: c_double,c_int,c_int32_t,c_int64_t
    use iso_fortran_env, only: int32,int64
    use scifort_kinds, only: dp
    use scifort_linalg_qr_multiply, only: qr_apply,qr_multiply
    use scifort_linalg_cossin, only: cossin,cossin_separate
    use scifort_linalg_cdf2rdf, only: cdf2rdf
    use scifort_linalg_diagsvd, only: diagsvd
    use scifort_c_api_generated_qr_map_rr_matrix, only: &
        scifort_qr_map_rr_matrix_qr_apply
    use scifort_c_api_generated_qr_map_rr_matrix, only: &
        scifort_qr_map_rr_matrix_qr_multiply
    use scifort_c_api_generated_qr_map_rr_vector, only: &
        scifort_qr_map_rr_vector_qr_apply
    use scifort_c_api_generated_qr_map_rr_vector, only: &
        scifort_qr_map_rr_vector_qr_multiply
    use scifort_c_api_generated_qr_map_cc_matrix, only: &
        scifort_qr_map_cc_matrix_qr_apply
    use scifort_c_api_generated_qr_map_cc_matrix, only: &
        scifort_qr_map_cc_matrix_qr_multiply
    use scifort_c_api_generated_qr_map_cc_vector, only: &
        scifort_qr_map_cc_vector_qr_apply
    use scifort_c_api_generated_qr_map_cc_vector, only: &
        scifort_qr_map_cc_vector_qr_multiply
    use scifort_c_api_generated_qr_map_rc_matrix, only: &
        scifort_qr_map_rc_matrix_qr_multiply
    use scifort_c_api_generated_qr_map_rc_vector, only: &
        scifort_qr_map_rc_vector_qr_multiply
    use scifort_c_api_generated_qr_map_cr_matrix, only: &
        scifort_qr_map_cr_matrix_qr_multiply
    use scifort_c_api_generated_qr_map_cr_vector, only: &
        scifort_qr_map_cr_vector_qr_multiply
    use scifort_c_api_generated_cs_decomp_real, only: &
        scifort_cs_decomp_real_cossin
    use scifort_c_api_generated_cs_decomp_real, only: &
        scifort_cs_decomp_real_cossin_separate
    use scifort_c_api_generated_cs_decomp_complex, only: &
        scifort_cs_decomp_complex_cossin
    use scifort_c_api_generated_cs_decomp_complex, only: &
        scifort_cs_decomp_complex_cossin_separate
    use scifort_c_api_generated_eig_real_basis_complex, only: &
        scifort_eig_real_basis_complex_cdf2rdf
    use scifort_c_api_generated_eig_real_basis_complex_batch, only: &
        scifort_eig_real_basis_complex_batch_cdf2rdf
    use scifort_c_api_generated_eig_real_basis_real, only: &
        scifort_eig_real_basis_real_cdf2rdf
    use scifort_c_api_generated_eig_real_basis_real_batch, only: &
        scifort_eig_real_basis_real_batch_cdf2rdf
    use scifort_c_api_generated_eig_real_basis_real_values, only: &
        scifort_eig_real_basis_real_values_cdf2rdf
    use scifort_c_api_generated_eig_real_basis_real_values_batch, only: &
        scifort_eig_real_basis_real_values_batch_cdf2rdf
    use scifort_c_api_generated_svd_diagonal_i32, only: &
        scifort_svd_diagonal_i32_diagsvd
    use scifort_c_api_generated_svd_diagonal_i32_batch, only: &
        scifort_svd_diagonal_i32_batch_diagsvd
    use scifort_c_api_generated_svd_diagonal_i64, only: &
        scifort_svd_diagonal_i64_diagsvd
    use scifort_c_api_generated_svd_diagonal_i64_batch, only: &
        scifort_svd_diagonal_i64_batch_diagsvd
    use scifort_c_api_generated_svd_diagonal_r, only: &
        scifort_svd_diagonal_r_diagsvd
    use scifort_c_api_generated_svd_diagonal_r_batch, only: &
        scifort_svd_diagonal_r_batch_diagsvd
    use scifort_c_api_generated_svd_diagonal_c, only: &
        scifort_svd_diagonal_c_diagsvd
    use scifort_c_api_generated_svd_diagonal_c_batch, only: &
        scifort_svd_diagonal_c_batch_diagsvd
    implicit none
    block
        ! qr_map_rr_matrix.qr_apply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: k=2
        integer, parameter :: crows=2
        integer, parameter :: ccols=2
        integer, parameter :: prows=3
        integer, parameter :: pcols=2
        integer(c_int) :: status
        real(dp) :: n_af(m,n)
        real(c_double) :: c_af(m,n)
        real(dp) :: n_tau(k)
        real(c_double) :: c_tau(k)
        real(dp) :: n_c(crows,ccols)
        real(c_double) :: c_c(crows,ccols)
        real(dp) :: n_product(prows,pcols)
        real(c_double) :: c_product(prows,pcols)
        n_c=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp &
            ],shape(n_c))
        c_c=n_c
        n_af=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            0._dp &
            ],shape(n_af))
        c_af=n_af
        n_tau=reshape([ &
            2._dp, &
            2._dp &
            ],shape(n_tau))
        c_tau=n_tau
        call qr_apply( &
            af=n_af, &
            tau=n_tau, &
            c=n_c, &
            product=n_product, &
            status=status, &
            mode='left', &
            conjugate=.true.)
        if(status/=0) error stop 1
        call scifort_qr_map_rr_matrix_qr_apply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            crows=int(crows,c_int), &
            ccols=int(ccols,c_int), &
            prows=int(prows,c_int), &
            pcols=int(pcols,c_int), &
            af=c_af, &
            tau=c_tau, &
            c=c_c, &
            product=c_product, &
            status=status, &
            mode=1_c_int, &
            conjugate=1_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=c_product)) error stop 3
    end block
    block
        ! qr_map_rr_matrix.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: crows=2
        integer, parameter :: ccols=2
        integer, parameter :: prows=3
        integer, parameter :: pcols=2
        integer, parameter :: k=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        real(dp) :: n_c(crows,ccols)
        real(c_double) :: c_c(crows,ccols)
        real(dp) :: n_product(prows,pcols)
        real(c_double) :: c_product(prows,pcols)
        real(dp) :: n_r(k,n)
        real(c_double) :: c_r(k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp &
            ],shape(n_c))
        c_c=n_c
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            0._dp, &
            1._dp, &
            2._dp &
            ],shape(n_a))
        c_a=n_a
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_rr_matrix_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            crows=int(crows,c_int), &
            ccols=int(ccols,c_int), &
            prows=int(prows,c_int), &
            pcols=int(pcols,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=c_product)) error stop 3
        if(any(n_r/=c_r)) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! qr_map_rr_vector.qr_apply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: k=2
        integer, parameter :: cin=2
        integer, parameter :: cout=3
        integer(c_int) :: status
        real(dp) :: n_af(m,n)
        real(c_double) :: c_af(m,n)
        real(dp) :: n_tau(k)
        real(c_double) :: c_tau(k)
        real(dp) :: n_c(cin)
        real(c_double) :: c_c(cin)
        real(dp) :: n_product(cout)
        real(c_double) :: c_product(cout)
        n_c=reshape([ &
            1._dp, &
            0._dp &
            ],shape(n_c))
        c_c=n_c
        n_af=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            0._dp &
            ],shape(n_af))
        c_af=n_af
        n_tau=reshape([ &
            2._dp, &
            2._dp &
            ],shape(n_tau))
        c_tau=n_tau
        call qr_apply( &
            af=n_af, &
            tau=n_tau, &
            c=n_c, &
            product=n_product, &
            status=status, &
            mode='left', &
            conjugate=.true.)
        if(status/=0) error stop 1
        call scifort_qr_map_rr_vector_qr_apply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            cin=int(cin,c_int), &
            cout=int(cout,c_int), &
            af=c_af, &
            tau=c_tau, &
            c=c_c, &
            product=c_product, &
            status=status, &
            mode=1_c_int, &
            conjugate=1_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=c_product)) error stop 3
    end block
    block
        ! qr_map_rr_vector.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: cin=2
        integer, parameter :: cout=3
        integer, parameter :: k=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        real(dp) :: n_c(cin)
        real(c_double) :: c_c(cin)
        real(dp) :: n_product(cout)
        real(c_double) :: c_product(cout)
        real(dp) :: n_r(k,n)
        real(c_double) :: c_r(k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            1._dp, &
            0._dp &
            ],shape(n_c))
        c_c=n_c
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            0._dp, &
            1._dp, &
            2._dp &
            ],shape(n_a))
        c_a=n_a
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_rr_vector_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cin=int(cin,c_int), &
            cout=int(cout,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=c_product)) error stop 3
        if(any(n_r/=c_r)) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! qr_map_cc_matrix.qr_apply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: k=2
        integer, parameter :: crows=2
        integer, parameter :: ccols=2
        integer, parameter :: prows=3
        integer, parameter :: pcols=2
        integer(c_int) :: status
        complex(dp) :: n_af(m,n)
        real(c_double) :: c_af(2,m,n)
        complex(dp) :: n_tau(k)
        real(c_double) :: c_tau(2,k)
        complex(dp) :: n_c(crows,ccols)
        real(c_double) :: c_c(2,crows,ccols)
        complex(dp) :: n_product(prows,pcols)
        real(c_double) :: c_product(2,prows,pcols)
        n_c=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp) &
            ],shape(n_c))
        c_c(1,:,:)=real(n_c,dp)
        c_c(2,:,:)=aimag(n_c)
        n_af=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_af))
        c_af(1,:,:)=real(n_af,dp)
        c_af(2,:,:)=aimag(n_af)
        n_tau=reshape([ &
            cmplx(1._dp,1._dp,dp), &
            cmplx(1._dp,-1._dp,dp) &
            ],shape(n_tau))
        c_tau(1,:)=real(n_tau,dp)
        c_tau(2,:)=aimag(n_tau)
        call qr_apply( &
            af=n_af, &
            tau=n_tau, &
            c=n_c, &
            product=n_product, &
            status=status, &
            mode='left', &
            conjugate=.true.)
        if(status/=0) error stop 1
        call scifort_qr_map_cc_matrix_qr_apply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            crows=int(crows,c_int), &
            ccols=int(ccols,c_int), &
            prows=int(prows,c_int), &
            pcols=int(pcols,c_int), &
            af=c_af, &
            tau=c_tau, &
            c=c_c, &
            product=c_product, &
            status=status, &
            mode=1_c_int, &
            conjugate=1_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:,:),c_product(2,:,:),dp))) error stop 3
    end block
    block
        ! qr_map_cc_matrix.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: crows=2
        integer, parameter :: ccols=2
        integer, parameter :: prows=3
        integer, parameter :: pcols=2
        integer, parameter :: k=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_c(crows,ccols)
        real(c_double) :: c_c(2,crows,ccols)
        complex(dp) :: n_product(prows,pcols)
        real(c_double) :: c_product(2,prows,pcols)
        complex(dp) :: n_r(k,n)
        real(c_double) :: c_r(2,k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp) &
            ],shape(n_c))
        c_c(1,:,:)=real(n_c,dp)
        c_c(2,:,:)=aimag(n_c)
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.10000000000000001_dp,dp), &
            cmplx(3._dp,0.29999999999999999_dp,dp), &
            cmplx(0._dp,-0.10000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,-0.20000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_cc_matrix_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            crows=int(crows,c_int), &
            ccols=int(ccols,c_int), &
            prows=int(prows,c_int), &
            pcols=int(pcols,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:,:),c_product(2,:,:),dp))) error stop 3
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! qr_map_cc_vector.qr_apply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: k=2
        integer, parameter :: cin=2
        integer, parameter :: cout=3
        integer(c_int) :: status
        complex(dp) :: n_af(m,n)
        real(c_double) :: c_af(2,m,n)
        complex(dp) :: n_tau(k)
        real(c_double) :: c_tau(2,k)
        complex(dp) :: n_c(cin)
        real(c_double) :: c_c(2,cin)
        complex(dp) :: n_product(cout)
        real(c_double) :: c_product(2,cout)
        n_c=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        n_af=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_af))
        c_af(1,:,:)=real(n_af,dp)
        c_af(2,:,:)=aimag(n_af)
        n_tau=reshape([ &
            cmplx(1._dp,1._dp,dp), &
            cmplx(1._dp,-1._dp,dp) &
            ],shape(n_tau))
        c_tau(1,:)=real(n_tau,dp)
        c_tau(2,:)=aimag(n_tau)
        call qr_apply( &
            af=n_af, &
            tau=n_tau, &
            c=n_c, &
            product=n_product, &
            status=status, &
            mode='left', &
            conjugate=.true.)
        if(status/=0) error stop 1
        call scifort_qr_map_cc_vector_qr_apply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            cin=int(cin,c_int), &
            cout=int(cout,c_int), &
            af=c_af, &
            tau=c_tau, &
            c=c_c, &
            product=c_product, &
            status=status, &
            mode=1_c_int, &
            conjugate=1_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:),c_product(2,:),dp))) error stop 3
    end block
    block
        ! qr_map_cc_vector.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: cin=2
        integer, parameter :: cout=3
        integer, parameter :: k=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_c(cin)
        real(c_double) :: c_c(2,cin)
        complex(dp) :: n_product(cout)
        real(c_double) :: c_product(2,cout)
        complex(dp) :: n_r(k,n)
        real(c_double) :: c_r(2,k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.10000000000000001_dp,dp), &
            cmplx(3._dp,0.29999999999999999_dp,dp), &
            cmplx(0._dp,-0.10000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,-0.20000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_cc_vector_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cin=int(cin,c_int), &
            cout=int(cout,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:),c_product(2,:),dp))) error stop 3
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! qr_map_rc_matrix.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: crows=2
        integer, parameter :: ccols=2
        integer, parameter :: prows=3
        integer, parameter :: pcols=2
        integer, parameter :: k=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        complex(dp) :: n_c(crows,ccols)
        real(c_double) :: c_c(2,crows,ccols)
        complex(dp) :: n_product(prows,pcols)
        real(c_double) :: c_product(2,prows,pcols)
        complex(dp) :: n_r(k,n)
        real(c_double) :: c_r(2,k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp) &
            ],shape(n_c))
        c_c(1,:,:)=real(n_c,dp)
        c_c(2,:,:)=aimag(n_c)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            0._dp, &
            1._dp, &
            2._dp &
            ],shape(n_a))
        c_a=n_a
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_rc_matrix_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            crows=int(crows,c_int), &
            ccols=int(ccols,c_int), &
            prows=int(prows,c_int), &
            pcols=int(pcols,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:,:),c_product(2,:,:),dp))) error stop 3
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! qr_map_rc_vector.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: cin=2
        integer, parameter :: cout=3
        integer, parameter :: k=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        complex(dp) :: n_c(cin)
        real(c_double) :: c_c(2,cin)
        complex(dp) :: n_product(cout)
        real(c_double) :: c_product(2,cout)
        complex(dp) :: n_r(k,n)
        real(c_double) :: c_r(2,k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            0._dp, &
            1._dp, &
            2._dp &
            ],shape(n_a))
        c_a=n_a
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_rc_vector_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cin=int(cin,c_int), &
            cout=int(cout,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:),c_product(2,:),dp))) error stop 3
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! qr_map_cr_matrix.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: crows=2
        integer, parameter :: ccols=2
        integer, parameter :: prows=3
        integer, parameter :: pcols=2
        integer, parameter :: k=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        real(dp) :: n_c(crows,ccols)
        real(c_double) :: c_c(crows,ccols)
        complex(dp) :: n_product(prows,pcols)
        real(c_double) :: c_product(2,prows,pcols)
        complex(dp) :: n_r(k,n)
        real(c_double) :: c_r(2,k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp &
            ],shape(n_c))
        c_c=n_c
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.10000000000000001_dp,dp), &
            cmplx(3._dp,0.29999999999999999_dp,dp), &
            cmplx(0._dp,-0.10000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,-0.20000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_cr_matrix_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            crows=int(crows,c_int), &
            ccols=int(ccols,c_int), &
            prows=int(prows,c_int), &
            pcols=int(pcols,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:,:),c_product(2,:,:),dp))) error stop 3
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! qr_map_cr_vector.qr_multiply
        integer, parameter :: m=3
        integer, parameter :: n=2
        integer, parameter :: cin=2
        integer, parameter :: cout=3
        integer, parameter :: k=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        real(dp) :: n_c(cin)
        real(c_double) :: c_c(cin)
        complex(dp) :: n_product(cout)
        real(c_double) :: c_product(2,cout)
        complex(dp) :: n_r(k,n)
        real(c_double) :: c_r(2,k,n)
        integer(int32) :: n_pivots(n)
        integer(c_int32_t) :: c_pivots(n)
        n_c=reshape([ &
            1._dp, &
            0._dp &
            ],shape(n_c))
        c_c=n_c
        n_a=reshape([ &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.10000000000000001_dp,dp), &
            cmplx(3._dp,0.29999999999999999_dp,dp), &
            cmplx(0._dp,-0.10000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,-0.20000000000000001_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call qr_multiply( &
            a=n_a, &
            c=n_c, &
            product=n_product, &
            r=n_r, &
            status=status, &
            mode='left', &
            pivots=n_pivots, &
            conjugate=.false.)
        if(status/=0) error stop 1
        call scifort_qr_map_cr_vector_qr_multiply( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cin=int(cin,c_int), &
            cout=int(cout,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            c=c_c, &
            product=c_product, &
            r=c_r, &
            status=status, &
            mode=1_c_int, &
            want_pivots=1_c_int, &
            pivots=c_pivots, &
            conjugate=0_c_int)
        if(status/=0) error stop 2
        if(any(n_product/=cmplx(c_product(1,:),c_product(2,:),dp))) error stop 3
        if(any(n_r/=cmplx(c_r(1,:,:),c_r(2,:,:),dp))) error stop 3
        if(any(n_pivots/=c_pivots)) error stop 3
    end block
    block
        ! cs_decomp_real.cossin
        integer, parameter :: m=4
        integer, parameter :: urows=4
        integer, parameter :: ucols=4
        integer, parameter :: vrows=4
        integer, parameter :: vcols=4
        integer(c_int) :: status
        real(dp) :: n_x(m,m)
        real(c_double) :: c_x(m,m)
        real(dp) :: n_u(urows,ucols)
        real(c_double) :: c_u(urows,ucols)
        real(dp) :: n_cs(m,m)
        real(c_double) :: c_cs(m,m)
        real(dp) :: n_vt(vrows,vcols)
        real(c_double) :: c_vt(vrows,vcols)
        n_x=reshape([ &
            0.98006657784124163_dp, &
            0._dp, &
            0.19866933079506122_dp, &
            0._dp, &
            0._dp, &
            0.7648421872844885_dp, &
            0._dp, &
            0.64421768723769102_dp, &
            -0.19866933079506122_dp, &
            -0._dp, &
            0.98006657784124163_dp, &
            0._dp, &
            -0._dp, &
            -0.64421768723769102_dp, &
            0._dp, &
            0.7648421872844885_dp &
            ],shape(n_x))
        c_x=n_x
        call cossin( &
            x=n_x, &
            p=2, &
            q=2, &
            u=n_u, &
            cs=n_cs, &
            vt=n_vt, &
            status=status, &
            swap_sign=.false., &
            compute_u=.true., &
            compute_vh=.true.)
        if(status/=0) error stop 1
        call scifort_cs_decomp_real_cossin( &
            m=int(m,c_int), &
            urows=int(urows,c_int), &
            ucols=int(ucols,c_int), &
            vrows=int(vrows,c_int), &
            vcols=int(vcols,c_int), &
            x=c_x, &
            p=2_c_int, &
            q=2_c_int, &
            u=c_u, &
            cs=c_cs, &
            vt=c_vt, &
            status=status, &
            swap_sign=0_c_int, &
            compute_u=1_c_int, &
            compute_vh=1_c_int)
        if(status/=0) error stop 2
        if(any(n_u/=c_u)) error stop 3
        if(any(n_cs/=c_cs)) error stop 3
        if(any(n_vt/=c_vt)) error stop 3
    end block
    block
        ! cs_decomp_real.cossin_separate
        integer, parameter :: m=4
        integer, parameter :: pd=2
        integer, parameter :: mp=2
        integer, parameter :: angles=2
        integer, parameter :: qd=2
        integer, parameter :: mq=2
        integer(c_int) :: status
        real(dp) :: n_x(m,m)
        real(c_double) :: c_x(m,m)
        real(dp) :: n_u1(pd,pd)
        real(c_double) :: c_u1(pd,pd)
        real(dp) :: n_u2(mp,mp)
        real(c_double) :: c_u2(mp,mp)
        real(dp) :: n_theta(angles)
        real(c_double) :: c_theta(angles)
        real(dp) :: n_v1t(qd,qd)
        real(c_double) :: c_v1t(qd,qd)
        real(dp) :: n_v2t(mq,mq)
        real(c_double) :: c_v2t(mq,mq)
        n_x=reshape([ &
            0.98006657784124163_dp, &
            0._dp, &
            0.19866933079506122_dp, &
            0._dp, &
            0._dp, &
            0.7648421872844885_dp, &
            0._dp, &
            0.64421768723769102_dp, &
            -0.19866933079506122_dp, &
            -0._dp, &
            0.98006657784124163_dp, &
            0._dp, &
            -0._dp, &
            -0.64421768723769102_dp, &
            0._dp, &
            0.7648421872844885_dp &
            ],shape(n_x))
        c_x=n_x
        call cossin_separate( &
            x=n_x, &
            p=2, &
            q=2, &
            u1=n_u1, &
            u2=n_u2, &
            theta=n_theta, &
            v1t=n_v1t, &
            v2t=n_v2t, &
            status=status, &
            swap_sign=.false.)
        if(status/=0) error stop 1
        call scifort_cs_decomp_real_cossin_separate( &
            m=int(m,c_int), &
            pd=int(pd,c_int), &
            mp=int(mp,c_int), &
            angles=int(angles,c_int), &
            qd=int(qd,c_int), &
            mq=int(mq,c_int), &
            x=c_x, &
            p=2_c_int, &
            q=2_c_int, &
            u1=c_u1, &
            u2=c_u2, &
            theta=c_theta, &
            v1t=c_v1t, &
            v2t=c_v2t, &
            status=status, &
            swap_sign=0_c_int)
        if(status/=0) error stop 2
        if(any(n_u1/=c_u1)) error stop 3
        if(any(n_u2/=c_u2)) error stop 3
        if(any(n_theta/=c_theta)) error stop 3
        if(any(n_v1t/=c_v1t)) error stop 3
        if(any(n_v2t/=c_v2t)) error stop 3
    end block
    block
        ! cs_decomp_complex.cossin
        integer, parameter :: m=4
        integer, parameter :: urows=4
        integer, parameter :: ucols=4
        integer, parameter :: vrows=4
        integer, parameter :: vcols=4
        integer(c_int) :: status
        complex(dp) :: n_x(m,m)
        real(c_double) :: c_x(2,m,m)
        complex(dp) :: n_u(urows,ucols)
        real(c_double) :: c_u(2,urows,ucols)
        real(dp) :: n_cs(m,m)
        real(c_double) :: c_cs(m,m)
        complex(dp) :: n_vh(vrows,vcols)
        real(c_double) :: c_vh(2,vrows,vcols)
        n_x=reshape([ &
            cmplx(0.98006657784124163_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(-0.19866933079506122_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0.7648421872844885_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,-0.64421768723769102_dp,dp), &
            cmplx(-0.19866933079506122_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(-0.98006657784124163_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,-0.64421768723769102_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,-0.7648421872844885_dp,dp) &
            ],shape(n_x))
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        call cossin( &
            x=n_x, &
            p=2, &
            q=2, &
            u=n_u, &
            cs=n_cs, &
            vh=n_vh, &
            status=status, &
            swap_sign=.false., &
            compute_u=.true., &
            compute_vh=.true.)
        if(status/=0) error stop 1
        call scifort_cs_decomp_complex_cossin( &
            m=int(m,c_int), &
            urows=int(urows,c_int), &
            ucols=int(ucols,c_int), &
            vrows=int(vrows,c_int), &
            vcols=int(vcols,c_int), &
            x=c_x, &
            p=2_c_int, &
            q=2_c_int, &
            u=c_u, &
            cs=c_cs, &
            vh=c_vh, &
            status=status, &
            swap_sign=0_c_int, &
            compute_u=1_c_int, &
            compute_vh=1_c_int)
        if(status/=0) error stop 2
        if(any(n_u/=cmplx(c_u(1,:,:),c_u(2,:,:),dp))) error stop 3
        if(any(n_cs/=c_cs)) error stop 3
        if(any(n_vh/=cmplx(c_vh(1,:,:),c_vh(2,:,:),dp))) error stop 3
    end block
    block
        ! cs_decomp_complex.cossin_separate
        integer, parameter :: m=4
        integer, parameter :: pd=2
        integer, parameter :: mp=2
        integer, parameter :: angles=2
        integer, parameter :: qd=2
        integer, parameter :: mq=2
        integer(c_int) :: status
        complex(dp) :: n_x(m,m)
        real(c_double) :: c_x(2,m,m)
        complex(dp) :: n_u1(pd,pd)
        real(c_double) :: c_u1(2,pd,pd)
        complex(dp) :: n_u2(mp,mp)
        real(c_double) :: c_u2(2,mp,mp)
        real(dp) :: n_theta(angles)
        real(c_double) :: c_theta(angles)
        complex(dp) :: n_v1h(qd,qd)
        real(c_double) :: c_v1h(2,qd,qd)
        complex(dp) :: n_v2h(mq,mq)
        real(c_double) :: c_v2h(2,mq,mq)
        n_x=reshape([ &
            cmplx(0.98006657784124163_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(-0.19866933079506122_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0.7648421872844885_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,-0.64421768723769102_dp,dp), &
            cmplx(-0.19866933079506122_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(-0.98006657784124163_dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,-0.64421768723769102_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,-0.7648421872844885_dp,dp) &
            ],shape(n_x))
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        call cossin_separate( &
            x=n_x, &
            p=2, &
            q=2, &
            u1=n_u1, &
            u2=n_u2, &
            theta=n_theta, &
            v1h=n_v1h, &
            v2h=n_v2h, &
            status=status, &
            swap_sign=.false.)
        if(status/=0) error stop 1
        call scifort_cs_decomp_complex_cossin_separate( &
            m=int(m,c_int), &
            pd=int(pd,c_int), &
            mp=int(mp,c_int), &
            angles=int(angles,c_int), &
            qd=int(qd,c_int), &
            mq=int(mq,c_int), &
            x=c_x, &
            p=2_c_int, &
            q=2_c_int, &
            u1=c_u1, &
            u2=c_u2, &
            theta=c_theta, &
            v1h=c_v1h, &
            v2h=c_v2h, &
            status=status, &
            swap_sign=0_c_int)
        if(status/=0) error stop 2
        if(any(n_u1/=cmplx(c_u1(1,:,:),c_u1(2,:,:),dp))) error stop 3
        if(any(n_u2/=cmplx(c_u2(1,:,:),c_u2(2,:,:),dp))) error stop 3
        if(any(n_theta/=c_theta)) error stop 3
        if(any(n_v1h/=cmplx(c_v1h(1,:,:),c_v1h(2,:,:),dp))) error stop 3
        if(any(n_v2h/=cmplx(c_v2h(1,:,:),c_v2h(2,:,:),dp))) error stop 3
    end block
    block
        ! eig_real_basis_complex.cdf2rdf
        integer, parameter :: n=2
        integer(c_int) :: status
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_v(n,n)
        real(c_double) :: c_v(2,n,n)
        real(dp) :: n_wr(n,n)
        real(c_double) :: c_wr(n,n)
        real(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(n,n)
        n_w=reshape([ &
            cmplx(1._dp,2._dp,dp), &
            cmplx(1._dp,-2._dp,dp) &
            ],shape(n_w))
        c_w(1,:)=real(n_w,dp)
        c_w(2,:)=aimag(n_w)
        n_v=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(-0._dp,-1._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,1._dp,dp) &
            ],shape(n_v))
        c_v(1,:,:)=real(n_v,dp)
        c_v(2,:,:)=aimag(n_v)
        call cdf2rdf( &
            w=n_w, &
            v=n_v, &
            wr=n_wr, &
            vr=n_vr, &
            status=status)
        if(status/=0) error stop 1
        call scifort_eig_real_basis_complex_cdf2rdf( &
            n=int(n,c_int), &
            w=c_w, &
            v=c_v, &
            wr=c_wr, &
            vr=c_vr, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_wr/=c_wr)) error stop 3
        if(any(n_vr/=c_vr)) error stop 3
    end block
    block
        ! eig_real_basis_complex_batch.cdf2rdf
        integer, parameter :: batch=2
        integer, parameter :: n=2
        integer(c_int) :: status
        complex(dp) :: n_w(batch,n)
        real(c_double) :: c_w(2,batch,n)
        complex(dp) :: n_v(batch,n,n)
        real(c_double) :: c_v(2,batch,n,n)
        real(dp) :: n_wr(batch,n,n)
        real(c_double) :: c_wr(batch,n,n)
        real(dp) :: n_vr(batch,n,n)
        real(c_double) :: c_vr(batch,n,n)
        n_w=reshape([ &
            cmplx(1._dp,2._dp,dp), &
            cmplx(2._dp,4._dp,dp), &
            cmplx(1._dp,-2._dp,dp), &
            cmplx(2._dp,-4._dp,dp) &
            ],shape(n_w))
        c_w(1,:,:)=real(n_w,dp)
        c_w(2,:,:)=aimag(n_w)
        n_v=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(-0._dp,-1._dp,dp), &
            cmplx(-0._dp,-1._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,1._dp,dp), &
            cmplx(0._dp,1._dp,dp) &
            ],shape(n_v))
        c_v(1,:,:,:)=real(n_v,dp)
        c_v(2,:,:,:)=aimag(n_v)
        call cdf2rdf( &
            w=n_w, &
            v=n_v, &
            wr=n_wr, &
            vr=n_vr, &
            status=status)
        if(status/=0) error stop 1
        call scifort_eig_real_basis_complex_batch_cdf2rdf( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            w=c_w, &
            v=c_v, &
            wr=c_wr, &
            vr=c_vr, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_wr/=c_wr)) error stop 3
        if(any(n_vr/=c_vr)) error stop 3
    end block
    block
        ! eig_real_basis_real.cdf2rdf
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_w(n)
        real(c_double) :: c_w(n)
        real(dp) :: n_v(n,n)
        real(c_double) :: c_v(n,n)
        real(dp) :: n_wr(n,n)
        real(c_double) :: c_wr(n,n)
        real(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(n,n)
        n_w=reshape([ &
            1._dp, &
            2._dp &
            ],shape(n_w))
        c_w=n_w
        n_v=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp &
            ],shape(n_v))
        c_v=n_v
        call cdf2rdf( &
            w=n_w, &
            v=n_v, &
            wr=n_wr, &
            vr=n_vr, &
            status=status)
        if(status/=0) error stop 1
        call scifort_eig_real_basis_real_cdf2rdf( &
            n=int(n,c_int), &
            w=c_w, &
            v=c_v, &
            wr=c_wr, &
            vr=c_vr, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_wr/=c_wr)) error stop 3
        if(any(n_vr/=c_vr)) error stop 3
    end block
    block
        ! eig_real_basis_real_batch.cdf2rdf
        integer, parameter :: batch=2
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_w(batch,n)
        real(c_double) :: c_w(batch,n)
        real(dp) :: n_v(batch,n,n)
        real(c_double) :: c_v(batch,n,n)
        real(dp) :: n_wr(batch,n,n)
        real(c_double) :: c_wr(batch,n,n)
        real(dp) :: n_vr(batch,n,n)
        real(c_double) :: c_vr(batch,n,n)
        n_w=reshape([ &
            1._dp, &
            2._dp, &
            2._dp, &
            4._dp &
            ],shape(n_w))
        c_w=n_w
        n_v=reshape([ &
            1._dp, &
            1._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            1._dp &
            ],shape(n_v))
        c_v=n_v
        call cdf2rdf( &
            w=n_w, &
            v=n_v, &
            wr=n_wr, &
            vr=n_vr, &
            status=status)
        if(status/=0) error stop 1
        call scifort_eig_real_basis_real_batch_cdf2rdf( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            w=c_w, &
            v=c_v, &
            wr=c_wr, &
            vr=c_vr, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_wr/=c_wr)) error stop 3
        if(any(n_vr/=c_vr)) error stop 3
    end block
    block
        ! eig_real_basis_real_values.cdf2rdf
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_w(n)
        real(c_double) :: c_w(n)
        complex(dp) :: n_v(n,n)
        real(c_double) :: c_v(2,n,n)
        real(dp) :: n_wr(n,n)
        real(c_double) :: c_wr(n,n)
        real(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(n,n)
        n_w=reshape([ &
            1._dp, &
            2._dp &
            ],shape(n_w))
        c_w=n_w
        n_v=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp) &
            ],shape(n_v))
        c_v(1,:,:)=real(n_v,dp)
        c_v(2,:,:)=aimag(n_v)
        call cdf2rdf( &
            w=n_w, &
            v=n_v, &
            wr=n_wr, &
            vr=n_vr, &
            status=status)
        if(status/=0) error stop 1
        call scifort_eig_real_basis_real_values_cdf2rdf( &
            n=int(n,c_int), &
            w=c_w, &
            v=c_v, &
            wr=c_wr, &
            vr=c_vr, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_wr/=c_wr)) error stop 3
        if(any(n_vr/=c_vr)) error stop 3
    end block
    block
        ! eig_real_basis_real_values_batch.cdf2rdf
        integer, parameter :: batch=2
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_w(batch,n)
        real(c_double) :: c_w(batch,n)
        complex(dp) :: n_v(batch,n,n)
        real(c_double) :: c_v(2,batch,n,n)
        real(dp) :: n_wr(batch,n,n)
        real(c_double) :: c_wr(batch,n,n)
        real(dp) :: n_vr(batch,n,n)
        real(c_double) :: c_vr(batch,n,n)
        n_w=reshape([ &
            1._dp, &
            2._dp, &
            2._dp, &
            4._dp &
            ],shape(n_w))
        c_w=n_w
        n_v=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(1._dp,0.25_dp,dp) &
            ],shape(n_v))
        c_v(1,:,:,:)=real(n_v,dp)
        c_v(2,:,:,:)=aimag(n_v)
        call cdf2rdf( &
            w=n_w, &
            v=n_v, &
            wr=n_wr, &
            vr=n_vr, &
            status=status)
        if(status/=0) error stop 1
        call scifort_eig_real_basis_real_values_batch_cdf2rdf( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            w=c_w, &
            v=c_v, &
            wr=c_wr, &
            vr=c_vr, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_wr/=c_wr)) error stop 3
        if(any(n_vr/=c_vr)) error stop 3
    end block
    block
        ! svd_diagonal_i32.diagsvd
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        integer(int32) :: n_singular_values(k)
        integer(c_int32_t) :: c_singular_values(k)
        integer(int32) :: n_result_matrix(rows,cols)
        integer(c_int32_t) :: c_result_matrix(rows,cols)
        n_singular_values=reshape([ &
            1_int32, &
            2_int32 &
            ],shape(n_singular_values))
        c_singular_values=n_singular_values
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_i32_diagsvd( &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=c_result_matrix)) error stop 3
    end block
    block
        ! svd_diagonal_i32_batch.diagsvd
        integer, parameter :: batch=2
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        integer(int32) :: n_singular_values(batch,k)
        integer(c_int32_t) :: c_singular_values(batch,k)
        integer(int32) :: n_result_matrix(batch,rows,cols)
        integer(c_int32_t) :: c_result_matrix(batch,rows,cols)
        n_singular_values=reshape([ &
            1_int32, &
            1_int32, &
            2_int32, &
            2_int32 &
            ],shape(n_singular_values))
        c_singular_values=n_singular_values
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_i32_batch_diagsvd( &
            batch=int(batch,c_int), &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=c_result_matrix)) error stop 3
    end block
    block
        ! svd_diagonal_i64.diagsvd
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        integer(int64) :: n_singular_values(k)
        integer(c_int64_t) :: c_singular_values(k)
        integer(int64) :: n_result_matrix(rows,cols)
        integer(c_int64_t) :: c_result_matrix(rows,cols)
        n_singular_values=reshape([ &
            9007199254740993_int64, &
            9007199254740994_int64 &
            ],shape(n_singular_values))
        c_singular_values=n_singular_values
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_i64_diagsvd( &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=c_result_matrix)) error stop 3
    end block
    block
        ! svd_diagonal_i64_batch.diagsvd
        integer, parameter :: batch=2
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        integer(int64) :: n_singular_values(batch,k)
        integer(c_int64_t) :: c_singular_values(batch,k)
        integer(int64) :: n_result_matrix(batch,rows,cols)
        integer(c_int64_t) :: c_result_matrix(batch,rows,cols)
        n_singular_values=reshape([ &
            9007199254740993_int64, &
            9007199254740993_int64, &
            9007199254740994_int64, &
            9007199254740994_int64 &
            ],shape(n_singular_values))
        c_singular_values=n_singular_values
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_i64_batch_diagsvd( &
            batch=int(batch,c_int), &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=c_result_matrix)) error stop 3
    end block
    block
        ! svd_diagonal_r.diagsvd
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        real(dp) :: n_singular_values(k)
        real(c_double) :: c_singular_values(k)
        real(dp) :: n_result_matrix(rows,cols)
        real(c_double) :: c_result_matrix(rows,cols)
        n_singular_values=reshape([ &
            1._dp, &
            2._dp &
            ],shape(n_singular_values))
        c_singular_values=n_singular_values
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_r_diagsvd( &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=c_result_matrix)) error stop 3
    end block
    block
        ! svd_diagonal_r_batch.diagsvd
        integer, parameter :: batch=2
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        real(dp) :: n_singular_values(batch,k)
        real(c_double) :: c_singular_values(batch,k)
        real(dp) :: n_result_matrix(batch,rows,cols)
        real(c_double) :: c_result_matrix(batch,rows,cols)
        n_singular_values=reshape([ &
            1._dp, &
            1._dp, &
            2._dp, &
            2._dp &
            ],shape(n_singular_values))
        c_singular_values=n_singular_values
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_r_batch_diagsvd( &
            batch=int(batch,c_int), &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=c_result_matrix)) error stop 3
    end block
    block
        ! svd_diagonal_c.diagsvd
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        complex(dp) :: n_singular_values(k)
        real(c_double) :: c_singular_values(2,k)
        complex(dp) :: n_result_matrix(rows,cols)
        real(c_double) :: c_result_matrix(2,rows,cols)
        n_singular_values=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,-0.5_dp,dp) &
            ],shape(n_singular_values))
        c_singular_values(1,:)=real(n_singular_values,dp)
        c_singular_values(2,:)=aimag(n_singular_values)
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_c_diagsvd( &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=cmplx(c_result_matrix(1,:,:),c_result_matrix(2,:,:),dp))) error stop 3
    end block
    block
        ! svd_diagonal_c_batch.diagsvd
        integer, parameter :: batch=2
        integer, parameter :: k=2
        integer, parameter :: rows=3
        integer, parameter :: cols=2
        integer(c_int) :: status
        complex(dp) :: n_singular_values(batch,k)
        real(c_double) :: c_singular_values(2,batch,k)
        complex(dp) :: n_result_matrix(batch,rows,cols)
        real(c_double) :: c_result_matrix(2,batch,rows,cols)
        n_singular_values=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,-0.5_dp,dp), &
            cmplx(2._dp,-0.5_dp,dp) &
            ],shape(n_singular_values))
        c_singular_values(1,:,:)=real(n_singular_values,dp)
        c_singular_values(2,:,:)=aimag(n_singular_values)
        call diagsvd( &
            singular_values=n_singular_values, &
            m=3, &
            n=2, &
            result_matrix=n_result_matrix, &
            status=status)
        if(status/=0) error stop 1
        call scifort_svd_diagonal_c_batch_diagsvd( &
            batch=int(batch,c_int), &
            k=int(k,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            singular_values=c_singular_values, &
            m=3_c_int, &
            n=2_c_int, &
            result_matrix=c_result_matrix, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_result_matrix/=cmplx(c_result_matrix(1,:,:,:),c_result_matrix(2,:,:,:),dp))) error stop 3
    end block
    print *, 'Native/C agreement: 30 factor-map methods'
end program
