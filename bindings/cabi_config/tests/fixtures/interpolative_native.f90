! SPDX-License-Identifier: MIT
program interpolative_native_agreement
    use iso_c_binding, only: c_double,c_int,c_int64_t
    use scifort_kinds, only: dp
    use scifort_linalg_interpolative, only: interp_decomp,reconstruct_skel_matrix, &
        reconstruct_interp_matrix,reconstruct_matrix_from_id,id_to_svd
    use scifort_linalg_interpolative_random, only: randomized_interp_decomp
    use scifort_linalg_interpolative_svd, only: interpolative_svd
    use scifort_linalg_interpolative_svd_random, only: randomized_interpolative_svd
    use scifort_c_api_generated_id_adaptive_real, only: &
        scifort_id_adaptive_real_interp_decomp_tol
    use scifort_c_api_generated_id_adaptive_real, only: &
        scifort_id_adaptive_real_randomized_interp_decomp_tol
    use scifort_c_api_generated_id_adaptive_real, only: &
        scifort_id_adaptive_real_interpolative_svd_tol
    use scifort_c_api_generated_id_adaptive_real, only: &
        scifort_id_adaptive_real_randomized_interpolative_svd_tol
    use scifort_c_api_generated_id_adaptive_complex, only: &
        scifort_id_adaptive_complex_interp_decomp_tol
    use scifort_c_api_generated_id_adaptive_complex, only: &
        scifort_id_adaptive_complex_randomized_interp_decomp_tol
    use scifort_c_api_generated_id_adaptive_complex, only: &
        scifort_id_adaptive_complex_interpolative_svd_tol
    use scifort_c_api_generated_id_adaptive_complex, only: &
        scifort_id_adaptive_complex_randomized_interpolative_svd_tol
    use scifort_c_api_generated_id_fixed_real, only: &
        scifort_id_fixed_real_interp_decomp
    use scifort_c_api_generated_id_fixed_real, only: &
        scifort_id_fixed_real_reconstruct_skel_matrix
    use scifort_c_api_generated_id_fixed_real, only: &
        scifort_id_fixed_real_reconstruct_interp_matrix
    use scifort_c_api_generated_id_fixed_real, only: &
        scifort_id_fixed_real_reconstruct_matrix_from_id
    use scifort_c_api_generated_id_fixed_real, only: &
        scifort_id_fixed_real_id_to_svd
    use scifort_c_api_generated_id_svd_real, only: &
        scifort_id_svd_real_interpolative_svd
    use scifort_c_api_generated_id_random_real, only: &
        scifort_id_random_real_randomized_interp_decomp
    use scifort_c_api_generated_id_svd_random_real, only: &
        scifort_id_svd_random_real_randomized_interpolative_svd
    use scifort_c_api_generated_id_fixed_complex, only: &
        scifort_id_fixed_complex_interp_decomp
    use scifort_c_api_generated_id_fixed_complex, only: &
        scifort_id_fixed_complex_reconstruct_skel_matrix
    use scifort_c_api_generated_id_fixed_complex, only: &
        scifort_id_fixed_complex_reconstruct_interp_matrix
    use scifort_c_api_generated_id_fixed_complex, only: &
        scifort_id_fixed_complex_reconstruct_matrix_from_id
    use scifort_c_api_generated_id_fixed_complex, only: &
        scifort_id_fixed_complex_id_to_svd
    use scifort_c_api_generated_id_svd_complex, only: &
        scifort_id_svd_complex_interpolative_svd
    use scifort_c_api_generated_id_random_complex, only: &
        scifort_id_random_complex_randomized_interp_decomp
    use scifort_c_api_generated_id_svd_random_complex, only: &
        scifort_id_svd_random_complex_randomized_interpolative_svd
    implicit none
    block
        ! id_adaptive_real.interp_decomp_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer :: n_k
        integer(c_int) :: c_k
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        real(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(cap,n)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call interp_decomp( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            idx=n_idx, &
            proj=n_proj, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_adaptive_real_interp_decomp_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            idx=c_idx, &
            proj=c_proj, &
            status=status)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=c_proj(:n_k,1:n-n_k))) error stop 3
    end block
    block
        ! id_adaptive_real.randomized_interp_decomp_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer :: n_k
        integer(c_int) :: c_k
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        real(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(cap,n)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call randomized_interp_decomp( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            idx=n_idx, &
            proj=n_proj, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_adaptive_real_randomized_interp_decomp_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            idx=c_idx, &
            proj=c_proj, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=c_proj(:n_k,1:n-n_k))) error stop 3
    end block
    block
        ! id_adaptive_real.interpolative_svd_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer :: n_k
        integer(c_int) :: c_k
        real(dp), allocatable :: n_u(:,:)
        real(c_double) :: c_u(m,cap)
        real(dp), allocatable :: n_s(:)
        real(c_double) :: c_s(cap)
        real(dp), allocatable :: n_v(:,:)
        real(c_double) :: c_v(n,cap)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call interpolative_svd( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_adaptive_real_interpolative_svd_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_u/=c_u)) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=c_v)) error stop 3
    end block
    block
        ! id_adaptive_real.randomized_interpolative_svd_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer :: n_k
        integer(c_int) :: c_k
        real(dp), allocatable :: n_u(:,:)
        real(c_double) :: c_u(m,cap)
        real(dp), allocatable :: n_s(:)
        real(c_double) :: c_s(cap)
        real(dp), allocatable :: n_v(:,:)
        real(c_double) :: c_v(n,cap)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call randomized_interpolative_svd( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_adaptive_real_randomized_interpolative_svd_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_u/=c_u)) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=c_v)) error stop 3
    end block
    block
        ! id_adaptive_complex.interp_decomp_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer :: n_k
        integer(c_int) :: c_k
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        complex(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(2,cap,n)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call interp_decomp( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            idx=n_idx, &
            proj=n_proj, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_adaptive_complex_interp_decomp_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            idx=c_idx, &
            proj=c_proj, &
            status=status)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=cmplx(c_proj(1,:n_k,1:n-n_k),c_proj(2,:n_k,1:n-n_k),dp))) error stop 3
    end block
    block
        ! id_adaptive_complex.randomized_interp_decomp_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer :: n_k
        integer(c_int) :: c_k
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        complex(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(2,cap,n)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call randomized_interp_decomp( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            idx=n_idx, &
            proj=n_proj, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_adaptive_complex_randomized_interp_decomp_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            idx=c_idx, &
            proj=c_proj, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=cmplx(c_proj(1,:n_k,1:n-n_k),c_proj(2,:n_k,1:n-n_k),dp))) error stop 3
    end block
    block
        ! id_adaptive_complex.interpolative_svd_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer :: n_k
        integer(c_int) :: c_k
        complex(dp), allocatable :: n_u(:,:)
        real(c_double) :: c_u(2,m,cap)
        real(dp), allocatable :: n_s(:)
        real(c_double) :: c_s(cap)
        complex(dp), allocatable :: n_v(:,:)
        real(c_double) :: c_v(2,n,cap)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call interpolative_svd( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_adaptive_complex_interpolative_svd_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_u/=cmplx(c_u(1,:,:),c_u(2,:,:),dp))) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=cmplx(c_v(1,:,:),c_v(2,:,:),dp))) error stop 3
    end block
    block
        ! id_adaptive_complex.randomized_interpolative_svd_tol
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: cap=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer :: n_k
        integer(c_int) :: c_k
        complex(dp), allocatable :: n_u(:,:)
        real(c_double) :: c_u(2,m,cap)
        real(dp), allocatable :: n_s(:)
        real(c_double) :: c_s(cap)
        complex(dp), allocatable :: n_v(:,:)
        real(c_double) :: c_v(2,n,cap)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call randomized_interpolative_svd( &
            a=n_a, &
            eps=1e-10_dp, &
            k=n_k, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_adaptive_complex_randomized_interpolative_svd_tol( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            cap=int(cap,c_int), &
            a=c_a, &
            eps=1e-10_dp, &
            k=c_k, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(n_k/=c_k) error stop 3
        if(any(n_u/=cmplx(c_u(1,:,:),c_u(2,:,:),dp))) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=cmplx(c_v(1,:,:),c_v(2,:,:),dp))) error stop 3
    end block
    block
        ! id_fixed_real.interp_decomp
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer, parameter :: tail=3
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        real(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(rank_extent,tail)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call interp_decomp( &
            a=n_a, &
            k=2_c_int, &
            idx=n_idx, &
            proj=n_proj, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_real_interp_decomp( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            tail=int(tail,c_int), &
            a=c_a, &
            k=2_c_int, &
            idx=c_idx, &
            proj=c_proj, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=c_proj)) error stop 3
    end block
    block
        ! id_fixed_real.reconstruct_skel_matrix
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        real(dp) :: n_b(m,rank_extent)
        real(c_double) :: c_b(m,rank_extent)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        call reconstruct_skel_matrix( &
            a=n_a, &
            k=2_c_int, &
            idx=n_idx, &
            b=n_b, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_real_reconstruct_skel_matrix( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            a=c_a, &
            k=2_c_int, &
            idx=c_idx, &
            b=c_b, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_b/=c_b)) error stop 3
    end block
    block
        ! id_fixed_real.reconstruct_interp_matrix
        integer, parameter :: n=5
        integer, parameter :: k=2
        integer, parameter :: tail=3
        integer(c_int) :: status
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        real(dp) :: n_proj(k,tail)
        real(c_double) :: c_proj(k,tail)
        real(dp) :: n_p(k,n)
        real(c_double) :: c_p(k,n)
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        n_proj=reshape([ &
            1._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            -1._dp, &
            2._dp &
            ],shape(n_proj))
        c_proj=n_proj
        call reconstruct_interp_matrix( &
            idx=n_idx, &
            proj=n_proj, &
            p=n_p, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_real_reconstruct_interp_matrix( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            tail=int(tail,c_int), &
            idx=c_idx, &
            proj=c_proj, &
            p=c_p, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_p/=c_p)) error stop 3
    end block
    block
        ! id_fixed_real.reconstruct_matrix_from_id
        integer, parameter :: m=4
        integer, parameter :: k=2
        integer, parameter :: n=5
        integer, parameter :: tail=3
        integer(c_int) :: status
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        real(dp) :: n_proj(k,tail)
        real(c_double) :: c_proj(k,tail)
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        n_b=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp &
            ],shape(n_b))
        c_b=n_b
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        n_proj=reshape([ &
            1._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            -1._dp, &
            2._dp &
            ],shape(n_proj))
        c_proj=n_proj
        call reconstruct_matrix_from_id( &
            b=n_b, &
            idx=n_idx, &
            proj=n_proj, &
            a=n_a, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_real_reconstruct_matrix_from_id( &
            m=int(m,c_int), &
            k=int(k,c_int), &
            n=int(n,c_int), &
            tail=int(tail,c_int), &
            b=c_b, &
            idx=c_idx, &
            proj=c_proj, &
            a=c_a, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_a/=c_a)) error stop 3
    end block
    block
        ! id_fixed_real.id_to_svd
        integer, parameter :: m=4
        integer, parameter :: k=2
        integer, parameter :: n=5
        integer, parameter :: tail=3
        integer(c_int) :: status
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        real(dp) :: n_proj(k,tail)
        real(c_double) :: c_proj(k,tail)
        real(dp) :: n_u(m,k)
        real(c_double) :: c_u(m,k)
        real(dp) :: n_s(k)
        real(c_double) :: c_s(k)
        real(dp) :: n_v(n,k)
        real(c_double) :: c_v(n,k)
        n_b=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp &
            ],shape(n_b))
        c_b=n_b
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        n_proj=reshape([ &
            1._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            -1._dp, &
            2._dp &
            ],shape(n_proj))
        c_proj=n_proj
        call id_to_svd( &
            b=n_b, &
            idx=n_idx, &
            proj=n_proj, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_real_id_to_svd( &
            m=int(m,c_int), &
            k=int(k,c_int), &
            n=int(n,c_int), &
            tail=int(tail,c_int), &
            b=c_b, &
            idx=c_idx, &
            proj=c_proj, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_u/=c_u)) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=c_v)) error stop 3
    end block
    block
        ! id_svd_real.interpolative_svd
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        real(dp) :: n_u(m,rank_extent)
        real(c_double) :: c_u(m,rank_extent)
        real(dp) :: n_s(rank_extent)
        real(c_double) :: c_s(rank_extent)
        real(dp) :: n_v(n,rank_extent)
        real(c_double) :: c_v(n,rank_extent)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call interpolative_svd( &
            a=n_a, &
            k=2_c_int, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_svd_real_interpolative_svd( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            a=c_a, &
            k=2_c_int, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_u/=c_u)) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=c_v)) error stop 3
    end block
    block
        ! id_random_real.randomized_interp_decomp
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer, parameter :: tail=3
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        real(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(rank_extent,tail)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call randomized_interp_decomp( &
            a=n_a, &
            k=2_c_int, &
            idx=n_idx, &
            proj=n_proj, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_random_real_randomized_interp_decomp( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            tail=int(tail,c_int), &
            a=c_a, &
            k=2_c_int, &
            idx=c_idx, &
            proj=c_proj, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=c_proj)) error stop 3
    end block
    block
        ! id_svd_random_real.randomized_interpolative_svd
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        real(dp) :: n_u(m,rank_extent)
        real(c_double) :: c_u(m,rank_extent)
        real(dp) :: n_s(rank_extent)
        real(c_double) :: c_s(rank_extent)
        real(dp) :: n_v(n,rank_extent)
        real(c_double) :: c_v(n,rank_extent)
        n_a=reshape([ &
            1._dp, &
            0._dp, &
            1._dp, &
            2._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            -1._dp, &
            1._dp, &
            1._dp, &
            2._dp, &
            1._dp, &
            2._dp, &
            -1._dp, &
            1._dp, &
            5._dp, &
            -1._dp, &
            2._dp, &
            1._dp, &
            -4._dp &
            ],shape(n_a))
        c_a=n_a
        call randomized_interpolative_svd( &
            a=n_a, &
            k=2_c_int, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_svd_random_real_randomized_interpolative_svd( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            a=c_a, &
            k=2_c_int, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(any(n_u/=c_u)) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=c_v)) error stop 3
    end block
    block
        ! id_fixed_complex.interp_decomp
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer, parameter :: tail=3
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        complex(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(2,rank_extent,tail)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call interp_decomp( &
            a=n_a, &
            k=2_c_int, &
            idx=n_idx, &
            proj=n_proj, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_complex_interp_decomp( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            tail=int(tail,c_int), &
            a=c_a, &
            k=2_c_int, &
            idx=c_idx, &
            proj=c_proj, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=cmplx(c_proj(1,:,:),c_proj(2,:,:),dp))) error stop 3
    end block
    block
        ! id_fixed_complex.reconstruct_skel_matrix
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        complex(dp) :: n_b(m,rank_extent)
        real(c_double) :: c_b(2,m,rank_extent)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        call reconstruct_skel_matrix( &
            a=n_a, &
            k=2_c_int, &
            idx=n_idx, &
            b=n_b, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_complex_reconstruct_skel_matrix( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            a=c_a, &
            k=2_c_int, &
            idx=c_idx, &
            b=c_b, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_b/=cmplx(c_b(1,:,:),c_b(2,:,:),dp))) error stop 3
    end block
    block
        ! id_fixed_complex.reconstruct_interp_matrix
        integer, parameter :: n=5
        integer, parameter :: k=2
        integer, parameter :: tail=3
        integer(c_int) :: status
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        complex(dp) :: n_proj(k,tail)
        real(c_double) :: c_proj(2,k,tail)
        complex(dp) :: n_p(k,n)
        real(c_double) :: c_p(2,k,n)
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        n_proj=reshape([ &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.20000000000000001_dp,dp), &
            cmplx(-1._dp,-0.10000000000000001_dp,dp), &
            cmplx(-1._dp,-0.10000000000000001_dp,dp), &
            cmplx(2._dp,0.10000000000000001_dp,dp) &
            ],shape(n_proj))
        c_proj(1,:,:)=real(n_proj,dp)
        c_proj(2,:,:)=aimag(n_proj)
        call reconstruct_interp_matrix( &
            idx=n_idx, &
            proj=n_proj, &
            p=n_p, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_complex_reconstruct_interp_matrix( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            tail=int(tail,c_int), &
            idx=c_idx, &
            proj=c_proj, &
            p=c_p, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_p/=cmplx(c_p(1,:,:),c_p(2,:,:),dp))) error stop 3
    end block
    block
        ! id_fixed_complex.reconstruct_matrix_from_id
        integer, parameter :: m=4
        integer, parameter :: k=2
        integer, parameter :: n=5
        integer, parameter :: tail=3
        integer(c_int) :: status
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        complex(dp) :: n_proj(k,tail)
        real(c_double) :: c_proj(2,k,tail)
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        n_b=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        n_proj=reshape([ &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.20000000000000001_dp,dp), &
            cmplx(-1._dp,-0.10000000000000001_dp,dp), &
            cmplx(-1._dp,-0.10000000000000001_dp,dp), &
            cmplx(2._dp,0.10000000000000001_dp,dp) &
            ],shape(n_proj))
        c_proj(1,:,:)=real(n_proj,dp)
        c_proj(2,:,:)=aimag(n_proj)
        call reconstruct_matrix_from_id( &
            b=n_b, &
            idx=n_idx, &
            proj=n_proj, &
            a=n_a, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_complex_reconstruct_matrix_from_id( &
            m=int(m,c_int), &
            k=int(k,c_int), &
            n=int(n,c_int), &
            tail=int(tail,c_int), &
            b=c_b, &
            idx=c_idx, &
            proj=c_proj, &
            a=c_a, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_a/=cmplx(c_a(1,:,:),c_a(2,:,:),dp))) error stop 3
    end block
    block
        ! id_fixed_complex.id_to_svd
        integer, parameter :: m=4
        integer, parameter :: k=2
        integer, parameter :: n=5
        integer, parameter :: tail=3
        integer(c_int) :: status
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        integer :: n_idx(n)
        integer(c_int) :: c_idx(n)
        complex(dp) :: n_proj(k,tail)
        real(c_double) :: c_proj(2,k,tail)
        complex(dp) :: n_u(m,k)
        real(c_double) :: c_u(2,m,k)
        real(dp) :: n_s(k)
        real(c_double) :: c_s(k)
        complex(dp) :: n_v(n,k)
        real(c_double) :: c_v(2,n,k)
        n_b=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        n_idx=reshape([ &
            1_c_int, &
            2_c_int, &
            3_c_int, &
            4_c_int, &
            5_c_int &
            ],shape(n_idx))
        c_idx=n_idx
        n_proj=reshape([ &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(2._dp,0.20000000000000001_dp,dp), &
            cmplx(-1._dp,-0.10000000000000001_dp,dp), &
            cmplx(-1._dp,-0.10000000000000001_dp,dp), &
            cmplx(2._dp,0.10000000000000001_dp,dp) &
            ],shape(n_proj))
        c_proj(1,:,:)=real(n_proj,dp)
        c_proj(2,:,:)=aimag(n_proj)
        call id_to_svd( &
            b=n_b, &
            idx=n_idx, &
            proj=n_proj, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_fixed_complex_id_to_svd( &
            m=int(m,c_int), &
            k=int(k,c_int), &
            n=int(n,c_int), &
            tail=int(tail,c_int), &
            b=c_b, &
            idx=c_idx, &
            proj=c_proj, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_u/=cmplx(c_u(1,:,:),c_u(2,:,:),dp))) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=cmplx(c_v(1,:,:),c_v(2,:,:),dp))) error stop 3
    end block
    block
        ! id_svd_complex.interpolative_svd
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_u(m,rank_extent)
        real(c_double) :: c_u(2,m,rank_extent)
        real(dp) :: n_s(rank_extent)
        real(c_double) :: c_s(rank_extent)
        complex(dp) :: n_v(n,rank_extent)
        real(c_double) :: c_v(2,n,rank_extent)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call interpolative_svd( &
            a=n_a, &
            k=2_c_int, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status)
        if(status/=0) error stop 1
        call scifort_id_svd_complex_interpolative_svd( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            a=c_a, &
            k=2_c_int, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_u/=cmplx(c_u(1,:,:),c_u(2,:,:),dp))) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=cmplx(c_v(1,:,:),c_v(2,:,:),dp))) error stop 3
    end block
    block
        ! id_random_complex.randomized_interp_decomp
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer, parameter :: tail=3
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer, allocatable :: n_idx(:)
        integer(c_int) :: c_idx(n)
        complex(dp), allocatable :: n_proj(:,:)
        real(c_double) :: c_proj(2,rank_extent,tail)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call randomized_interp_decomp( &
            a=n_a, &
            k=2_c_int, &
            idx=n_idx, &
            proj=n_proj, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_random_complex_randomized_interp_decomp( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            tail=int(tail,c_int), &
            a=c_a, &
            k=2_c_int, &
            idx=c_idx, &
            proj=c_proj, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(any(n_idx/=c_idx)) error stop 3
        if(any(n_proj/=cmplx(c_proj(1,:,:),c_proj(2,:,:),dp))) error stop 3
    end block
    block
        ! id_svd_random_complex.randomized_interpolative_svd
        integer, parameter :: m=4
        integer, parameter :: n=5
        integer, parameter :: rank_extent=2
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_u(m,rank_extent)
        real(c_double) :: c_u(2,m,rank_extent)
        real(dp) :: n_s(rank_extent)
        real(c_double) :: c_s(rank_extent)
        complex(dp) :: n_v(n,rank_extent)
        real(c_double) :: c_v(2,n,rank_extent)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(1._dp,0.5_dp,dp), &
            cmplx(-1._dp,-0.5_dp,dp), &
            cmplx(0.97499999999999998_dp,0.34999999999999998_dp,dp), &
            cmplx(0.90000000000000002_dp,0.69999999999999996_dp,dp), &
            cmplx(1.875_dp,1.05_dp,dp), &
            cmplx(1.05_dp,0._dp,dp), &
            cmplx(1.95_dp,0.69999999999999996_dp,dp), &
            cmplx(-0.94999999999999996_dp,-0.59999999999999998_dp,dp), &
            cmplx(1._dp,0.10000000000000001_dp,dp), &
            cmplx(4.8499999999999996_dp,2._dp,dp), &
            cmplx(-0.97499999999999998_dp,-0.34999999999999998_dp,dp), &
            cmplx(1.95_dp,1.1000000000000001_dp,dp), &
            cmplx(0.97500000000000009_dp,0.75_dp,dp), &
            cmplx(-3.8999999999999999_dp,-1.8_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call randomized_interpolative_svd( &
            a=n_a, &
            k=2_c_int, &
            u=n_u, &
            s=n_s, &
            v=n_v, &
            status=status, &
            seed=17_c_int64_t, &
            oversampling=2_c_int)
        if(status/=0) error stop 1
        call scifort_id_svd_random_complex_randomized_interpolative_svd( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rank_extent=int(rank_extent,c_int), &
            a=c_a, &
            k=2_c_int, &
            u=c_u, &
            s=c_s, &
            v=c_v, &
            status=status, &
            has_seed=1_c_int, &
            seed=17_c_int64_t, &
            has_oversampling=1_c_int, &
            oversampling=2_c_int)
        if(status/=0) error stop 2
        if(any(n_u/=cmplx(c_u(1,:,:),c_u(2,:,:),dp))) error stop 3
        if(any(n_s/=c_s)) error stop 3
        if(any(n_v/=cmplx(c_v(1,:,:),c_v(2,:,:),dp))) error stop 3
    end block
    print *, "Native/C agreement: 24 interpolative methods"
end program
