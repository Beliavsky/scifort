! SPDX-License-Identifier: MIT
program structured_matrix_native_comparison
    use iso_c_binding, only: c_int,c_double,c_int32_t,c_int64_t
    use iso_fortran_env, only: int32,int64
    use scifort_kinds, only: dp
    use scifort_structured_matrix_bridge, only: convolution_rows
    use scifort_linalg_circulant, only: circulant,solve_circulant
    use scifort_linalg_companion, only: companion,fiedler_companion
    use scifort_linalg_convolution_matrix, only: convolution_matrix
    use scifort_linalg_dft, only: dft
    use scifort_linalg_fiedler, only: fiedler
    use scifort_linalg_hadamard, only: hadamard
    use scifort_linalg_hankel, only: hankel
    use scifort_linalg_helmert, only: helmert
    use scifort_linalg_hilbert, only: hilbert,invhilbert
    use scifort_linalg_leslie, only: leslie
    use scifort_linalg_matmul_convolution_matrix, only: matmul_convolution_matrix
    use scifort_linalg_matmul_hankel, only: matmul_hankel
    use scifort_linalg_matmul_toeplitz, only: matmul_toeplitz
    use scifort_linalg_pascal, only: invpascal,pascal
    use scifort_c_api_generated_matrix_hilbert_real, only: scifort_matrix_hilbert_real_hilbert_f64
    use scifort_c_api_generated_matrix_hilbert_real, only: scifort_matrix_hilbert_real_invhilbert_f64
    use scifort_c_api_generated_matrix_hilbert_i64, only: scifort_matrix_hilbert_i64_invhilbert_i64
    use scifort_c_api_generated_matrix_pascal_real, only: scifort_matrix_pascal_real_pascal_f64
    use scifort_c_api_generated_matrix_pascal_real, only: scifort_matrix_pascal_real_invpascal_f64
    use scifort_c_api_generated_matrix_pascal_i64, only: scifort_matrix_pascal_i64_pascal_i64
    use scifort_c_api_generated_matrix_pascal_i64, only: scifort_matrix_pascal_i64_invpascal_i64
    use scifort_c_api_generated_matrix_hadamard_i32, only: scifort_matrix_hadamard_i32_hadamard_i32
    use scifort_c_api_generated_matrix_hadamard_i64, only: scifort_matrix_hadamard_i64_hadamard_i64
    use scifort_c_api_generated_matrix_hadamard_real, only: scifort_matrix_hadamard_real_hadamard_f64
    use scifort_c_api_generated_matrix_hadamard_complex, only: scifort_matrix_hadamard_complex_hadamard_f64
    use scifort_c_api_generated_matrix_dft, only: scifort_matrix_dft_dft_f64
    use scifort_c_api_generated_matrix_companion_real, only: scifort_matrix_companion_real_companion_f64
    use scifort_c_api_generated_matrix_companion_real, only: scifort_matrix_companion_real_fiedler_companion_f64
    use scifort_c_api_generated_matrix_fiedler_real, only: scifort_matrix_fiedler_real_fiedler_f64
    use scifort_c_api_generated_matrix_companion_real_batch, only: scifort_matrix_companion_real_batch_companion_f64
    use scifort_c_api_generated_matrix_companion_real_batch, only: scifort_matrix_companion_real_batch_fiedler_companion_f64
    use scifort_c_api_generated_matrix_fiedler_real_batch, only: scifort_matrix_fiedler_real_batch_fiedler_f64
    use scifort_c_api_generated_matrix_companion_complex, only: scifort_matrix_companion_complex_companion_f64
    use scifort_c_api_generated_matrix_companion_complex, only: scifort_matrix_companion_complex_fiedler_companion_f64
    use scifort_c_api_generated_matrix_fiedler_complex, only: scifort_matrix_fiedler_complex_fiedler_f64
    use scifort_c_api_generated_matrix_companion_complex_batch, only: scifort_matrix_companion_complex_batch_companion_f64
    use scifort_c_api_generated_matrix_companion_complex_batch, only: scifort_matrix_companion_complex_batch_fiedler_companion_f64
    use scifort_c_api_generated_matrix_fiedler_complex_batch, only: scifort_matrix_fiedler_complex_batch_fiedler_f64
    use scifort_c_api_generated_matrix_companion_integer, only: scifort_matrix_companion_integer_companion_f64
    use scifort_c_api_generated_matrix_companion_integer, only: scifort_matrix_companion_integer_fiedler_companion_f64
    use scifort_c_api_generated_matrix_fiedler_integer, only: scifort_matrix_fiedler_integer_fiedler_i32
    use scifort_c_api_generated_matrix_companion_integer_batch, only: scifort_matrix_companion_integer_batch_companion_f64
    use scifort_c_api_generated_matrix_companion_integer_batch, only: scifort_matrix_companion_integer_batch_fiedler_companion_f64
    use scifort_c_api_generated_matrix_fiedler_integer_batch, only: scifort_matrix_fiedler_integer_batch_fiedler_i32
    use scifort_c_api_generated_matrix_hankel_rr, only: scifort_matrix_hankel_rr_hankel_f64
    use scifort_c_api_generated_matrix_circulant_real, only: scifort_matrix_circulant_real_circulant_f64
    use scifort_c_api_generated_matrix_circulant_real, only: scifort_matrix_circulant_real_solve_circulant_f64
    use scifort_c_api_generated_matrix_circulant_real_matrix, only: scifort_matrix_circulant_real_matrix_solve_circulant_f64
    use scifort_c_api_generated_matrix_hankel_rc, only: scifort_matrix_hankel_rc_hankel_f64
    use scifort_c_api_generated_matrix_circulant_rc, only: scifort_matrix_circulant_rc_solve_circulant_f64
    use scifort_c_api_generated_matrix_circulant_rc_matrix, only: scifort_matrix_circulant_rc_matrix_solve_circulant_f64
    use scifort_c_api_generated_matrix_hankel_cr, only: scifort_matrix_hankel_cr_hankel_f64
    use scifort_c_api_generated_matrix_circulant_cr, only: scifort_matrix_circulant_cr_solve_circulant_f64
    use scifort_c_api_generated_matrix_circulant_cr_matrix, only: scifort_matrix_circulant_cr_matrix_solve_circulant_f64
    use scifort_c_api_generated_matrix_hankel_cc, only: scifort_matrix_hankel_cc_hankel_f64
    use scifort_c_api_generated_matrix_circulant_complex, only: scifort_matrix_circulant_complex_circulant_f64
    use scifort_c_api_generated_matrix_circulant_complex, only: scifort_matrix_circulant_complex_solve_circulant_f64
    use scifort_c_api_generated_matrix_circulant_complex_matrix, only: scifort_matrix_circulant_complex_matrix_solve_circulant_f64
    use scifort_c_api_generated_matrix_leslie_rr, only: scifort_matrix_leslie_rr_leslie_f64
    use scifort_c_api_generated_matrix_leslie_rc, only: scifort_matrix_leslie_rc_leslie_f64
    use scifort_c_api_generated_matrix_leslie_cr, only: scifort_matrix_leslie_cr_leslie_f64
    use scifort_c_api_generated_matrix_leslie_cc, only: scifort_matrix_leslie_cc_leslie_f64
    use scifort_c_api_generated_matrix_leslie_i32, only: scifort_matrix_leslie_i32_leslie_i32
    use scifort_c_api_generated_matrix_leslie_i64, only: scifort_matrix_leslie_i64_leslie_i64
    use scifort_c_api_generated_matrix_leslie_rr_batch, only: scifort_matrix_leslie_rr_batch_leslie_f64
    use scifort_c_api_generated_matrix_leslie_rc_batch, only: scifort_matrix_leslie_rc_batch_leslie_f64
    use scifort_c_api_generated_matrix_leslie_cr_batch, only: scifort_matrix_leslie_cr_batch_leslie_f64
    use scifort_c_api_generated_matrix_leslie_cc_batch, only: scifort_matrix_leslie_cc_batch_leslie_f64
    use scifort_c_api_generated_matrix_helmert, only: scifort_matrix_helmert_helmert_f64
    use scifort_c_api_generated_matrix_convolution_real, only: scifort_matrix_convolution_real_convolution_matrix_f64
    use scifort_c_api_generated_matrix_convolution_real_batch, only: scifort_matrix_convolution_real_batch_convolution_matrix_f64
    use scifort_c_api_generated_matrix_convolution_complex, only: scifort_matrix_convolution_complex_convolution_matrix_f64
    use scifort_c_api_generated_matrix_convolution_complex_batch, only: &
        scifort_matrix_convolution_complex_batch_convolution_matrix_f64
    use scifort_c_api_generated_matrix_convolution_integer, only: scifort_matrix_convolution_integer_convolution_matrix_i32
    use scifort_c_api_generated_matrix_convolution_integer_batch, only: &
        scifort_matrix_convolution_integer_batch_convolution_matrix_i32
    use scifort_c_api_generated_matrix_mm_toeplitz_rr, only: scifort_matrix_mm_toeplitz_rr_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_toeplitz_rr_matrix, only: scifort_matrix_mm_toeplitz_rr_matrix_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_toeplitz_rc, only: scifort_matrix_mm_toeplitz_rc_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_toeplitz_rc_matrix, only: scifort_matrix_mm_toeplitz_rc_matrix_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_toeplitz_cr, only: scifort_matrix_mm_toeplitz_cr_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_toeplitz_cr_matrix, only: scifort_matrix_mm_toeplitz_cr_matrix_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_toeplitz_cc, only: scifort_matrix_mm_toeplitz_cc_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_toeplitz_cc_matrix, only: scifort_matrix_mm_toeplitz_cc_matrix_matmul_toeplitz_f64
    use scifort_c_api_generated_matrix_mm_hankel_rr, only: scifort_matrix_mm_hankel_rr_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_hankel_rr_matrix, only: scifort_matrix_mm_hankel_rr_matrix_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_hankel_rc, only: scifort_matrix_mm_hankel_rc_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_hankel_rc_matrix, only: scifort_matrix_mm_hankel_rc_matrix_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_hankel_cr, only: scifort_matrix_mm_hankel_cr_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_hankel_cr_matrix, only: scifort_matrix_mm_hankel_cr_matrix_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_hankel_cc, only: scifort_matrix_mm_hankel_cc_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_hankel_cc_matrix, only: scifort_matrix_mm_hankel_cc_matrix_matmul_hankel_f64
    use scifort_c_api_generated_matrix_mm_conv_rr, only: scifort_matrix_mm_conv_rr_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_mm_conv_rr_matrix, only: scifort_matrix_mm_conv_rr_matrix_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_mm_conv_rc, only: scifort_matrix_mm_conv_rc_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_mm_conv_rc_matrix, only: scifort_matrix_mm_conv_rc_matrix_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_mm_conv_cr, only: scifort_matrix_mm_conv_cr_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_mm_conv_cr_matrix, only: scifort_matrix_mm_conv_cr_matrix_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_mm_conv_cc, only: scifort_matrix_mm_conv_cc_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_mm_conv_cc_matrix, only: scifort_matrix_mm_conv_cc_matrix_matmul_convolution_matrix_f64
    use scifort_c_api_generated_matrix_convolution_geometry, only: scifort_matrix_convolution_geometry_convolution_rows_f64
    implicit none
    block
        ! matrix_hilbert_real.hilbert.
        integer, parameter :: order=3
        integer :: n_n
        real(dp) :: n_h(order,order)
        real(c_double) :: c_h(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        n_n=3
        c_h=-71
        c_status=-71
        call hilbert( &
            n=n_n, &
            h=n_h, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_hilbert_real_hilbert_f64( &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_hilbert_real.invhilbert.
        integer, parameter :: order=3
        integer :: n_n
        real(dp) :: n_h(order,order)
        real(c_double) :: c_h(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        n_n=3
        c_h=-71
        c_status=-71
        call invhilbert( &
            n=n_n, &
            h=n_h, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_hilbert_real_invhilbert_f64( &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_hilbert_i64.invhilbert.
        integer, parameter :: order=3
        integer :: n_n
        integer(int64) :: n_h(order,order)
        integer(c_int64_t) :: c_h(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        n_n=3
        c_h=-71
        c_status=-71
        call invhilbert( &
            n=n_n, &
            h=n_h, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_hilbert_i64_invhilbert_i64( &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_pascal_real.invpascal.
        integer, parameter :: order=3
        integer :: n_n
        real(dp) :: n_p(order,order)
        real(c_double) :: c_p(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_kind
        n_n=3
        c_p=-71
        c_status=-71
        n_kind='symmetric'
        call invpascal( &
            n=n_n, &
            p=n_p, &
            status=n_status, &
            kind=n_kind)
        if (n_status/=0) error stop 2
        call scifort_matrix_pascal_real_invpascal_f64( &
            order=int(order,c_int), &
            n=n_n, &
            p=c_p, &
            status=c_status, &
            kind=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_p/=n_p)) error stop 4
    end block
    block
        ! matrix_pascal_real.pascal.
        integer, parameter :: order=3
        integer :: n_n
        real(dp) :: n_p(order,order)
        real(c_double) :: c_p(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_kind
        n_n=3
        c_p=-71
        c_status=-71
        n_kind='symmetric'
        call pascal( &
            n=n_n, &
            p=n_p, &
            status=n_status, &
            kind=n_kind)
        if (n_status/=0) error stop 2
        call scifort_matrix_pascal_real_pascal_f64( &
            order=int(order,c_int), &
            n=n_n, &
            p=c_p, &
            status=c_status, &
            kind=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_p/=n_p)) error stop 4
    end block
    block
        ! matrix_pascal_i64.invpascal.
        integer, parameter :: order=3
        integer :: n_n
        integer(int64) :: n_p(order,order)
        integer(c_int64_t) :: c_p(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_kind
        n_n=3
        c_p=-71
        c_status=-71
        n_kind='symmetric'
        call invpascal( &
            n=n_n, &
            p=n_p, &
            status=n_status, &
            kind=n_kind)
        if (n_status/=0) error stop 2
        call scifort_matrix_pascal_i64_invpascal_i64( &
            order=int(order,c_int), &
            n=n_n, &
            p=c_p, &
            status=c_status, &
            kind=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_p/=n_p)) error stop 4
    end block
    block
        ! matrix_pascal_i64.pascal.
        integer, parameter :: order=3
        integer :: n_n
        integer(int64) :: n_p(order,order)
        integer(c_int64_t) :: c_p(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_kind
        n_n=3
        c_p=-71
        c_status=-71
        n_kind='symmetric'
        call pascal( &
            n=n_n, &
            p=n_p, &
            status=n_status, &
            kind=n_kind)
        if (n_status/=0) error stop 2
        call scifort_matrix_pascal_i64_pascal_i64( &
            order=int(order,c_int), &
            n=n_n, &
            p=c_p, &
            status=c_status, &
            kind=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_p/=n_p)) error stop 4
    end block
    block
        ! matrix_hadamard_i32.hadamard.
        integer, parameter :: order=4
        integer :: n_n
        integer(int32) :: n_h(order,order)
        integer(c_int32_t) :: c_h(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        n_n=4
        c_h=-71
        c_status=-71
        call hadamard( &
            n=n_n, &
            h=n_h, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_hadamard_i32_hadamard_i32( &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_hadamard_i64.hadamard.
        integer, parameter :: order=4
        integer :: n_n
        integer(int64) :: n_h(order,order)
        integer(c_int64_t) :: c_h(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        n_n=4
        c_h=-71
        c_status=-71
        call hadamard( &
            n=n_n, &
            h=n_h, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_hadamard_i64_hadamard_i64( &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_hadamard_real.hadamard.
        integer, parameter :: order=4
        integer :: n_n
        real(dp) :: n_h(order,order)
        real(c_double) :: c_h(order,order)
        integer :: n_status
        integer(c_int) :: c_status
        n_n=4
        c_h=-71
        c_status=-71
        call hadamard( &
            n=n_n, &
            h=n_h, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_hadamard_real_hadamard_f64( &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_hadamard_complex.hadamard.
        integer, parameter :: order=4
        integer :: n_n
        complex(dp) :: n_h(order,order)
        real(c_double) :: c_h(2,order,order)
        integer :: n_status
        integer(c_int) :: c_status
        n_n=4
        c_h=-71
        c_status=-71
        call hadamard( &
            n=n_n, &
            h=n_h, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_hadamard_complex_hadamard_f64( &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_h(1,:,:),c_h(2,:,:),kind=dp)/=n_h)) error stop 4
    end block
    block
        ! matrix_dft.dft.
        integer, parameter :: order=3
        integer :: n_n
        complex(dp) :: n_a(order,order)
        real(c_double) :: c_a(2,order,order)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_scale
        n_n=3
        c_a=-71
        c_status=-71
        n_scale='none'
        call dft( &
            n=n_n, &
            a=n_a, &
            status=n_status, &
            scale=n_scale)
        if (n_status/=0) error stop 2
        call scifort_matrix_dft_dft_f64( &
            order=int(order,c_int), &
            n=n_n, &
            a=c_a, &
            status=c_status, &
            scale=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:),c_a(2,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_companion_real.companion.
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        real(dp) :: n_a(coefficients)
        real(dp) :: n_c(degree,degree)
        real(c_double) :: c_c(degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1._dp, &
            -3._dp, &
            2._dp &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_real_companion_f64( &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_companion_real.fiedler_companion.
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        real(dp) :: n_a(coefficients)
        real(dp) :: n_c(degree,degree)
        real(c_double) :: c_c(degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1._dp, &
            -3._dp, &
            2._dp &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call fiedler_companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_real_fiedler_companion_f64( &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_fiedler_real.fiedler.
        integer, parameter :: n=3
        real(dp) :: n_a(n)
        real(dp) :: n_f(n,n)
        real(c_double) :: c_f(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_a))
        c_f=-71
        c_status=-71
        call fiedler( &
            a=n_a, &
            f=n_f, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_fiedler_real_fiedler_f64( &
            n=int(n,c_int), &
            a=n_a, &
            f=c_f, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) error stop 4
    end block
    block
        ! matrix_companion_real_batch.companion.
        integer, parameter :: batch=2
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        real(dp) :: n_a(batch,coefficients)
        real(dp) :: n_c(batch,degree,degree)
        real(c_double) :: c_c(batch,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            -3._dp, &
            -4._dp, &
            2._dp, &
            -6._dp &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_real_batch_companion_f64( &
            batch=int(batch,c_int), &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_companion_real_batch.fiedler_companion.
        integer, parameter :: batch=2
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        real(dp) :: n_a(batch,coefficients)
        real(dp) :: n_c(batch,degree,degree)
        real(c_double) :: c_c(batch,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            -3._dp, &
            -4._dp, &
            2._dp, &
            -6._dp &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call fiedler_companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_real_batch_fiedler_companion_f64( &
            batch=int(batch,c_int), &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_fiedler_real_batch.fiedler.
        integer, parameter :: batch=2
        integer, parameter :: n=3
        real(dp) :: n_a(batch,n)
        real(dp) :: n_f(batch,n,n)
        real(c_double) :: c_f(batch,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1._dp, &
            -1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            7._dp &
            ],shape(n_a))
        c_f=-71
        c_status=-71
        call fiedler( &
            a=n_a, &
            f=n_f, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_fiedler_real_batch_fiedler_f64( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            f=c_f, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) error stop 4
    end block
    block
        ! matrix_companion_complex.companion.
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        complex(dp) :: n_a(coefficients)
        real(c_double) :: c_a(2,coefficients)
        complex(dp) :: n_c(degree,degree)
        real(c_double) :: c_c(2,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(-3._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp) &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        call companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_complex_companion_f64( &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=c_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_c(1,:,:),c_c(2,:,:),kind=dp)/=n_c)) error stop 4
    end block
    block
        ! matrix_companion_complex.fiedler_companion.
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        complex(dp) :: n_a(coefficients)
        real(c_double) :: c_a(2,coefficients)
        complex(dp) :: n_c(degree,degree)
        real(c_double) :: c_c(2,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(-3._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp) &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        call fiedler_companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_complex_fiedler_companion_f64( &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=c_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_c(1,:,:),c_c(2,:,:),kind=dp)/=n_c)) error stop 4
    end block
    block
        ! matrix_fiedler_complex.fiedler.
        integer, parameter :: n=3
        complex(dp) :: n_a(n)
        real(c_double) :: c_a(2,n)
        real(dp) :: n_f(n,n)
        real(c_double) :: c_f(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_a))
        c_f=-71
        c_status=-71
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        call fiedler( &
            a=n_a, &
            f=n_f, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_fiedler_complex_fiedler_f64( &
            n=int(n,c_int), &
            a=c_a, &
            f=c_f, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) error stop 4
    end block
    block
        ! matrix_companion_complex_batch.companion.
        integer, parameter :: batch=2
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        complex(dp) :: n_a(batch,coefficients)
        real(c_double) :: c_a(2,batch,coefficients)
        complex(dp) :: n_c(batch,degree,degree)
        real(c_double) :: c_c(2,batch,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(-3._dp,0._dp,dp), &
            cmplx(-4._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(-6._dp,0._dp,dp) &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_complex_batch_companion_f64( &
            batch=int(batch,c_int), &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=c_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_c(1,:,:,:),c_c(2,:,:,:),kind=dp)/=n_c)) error stop 4
    end block
    block
        ! matrix_companion_complex_batch.fiedler_companion.
        integer, parameter :: batch=2
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        complex(dp) :: n_a(batch,coefficients)
        real(c_double) :: c_a(2,batch,coefficients)
        complex(dp) :: n_c(batch,degree,degree)
        real(c_double) :: c_c(2,batch,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(-3._dp,0._dp,dp), &
            cmplx(-4._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(-6._dp,0._dp,dp) &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call fiedler_companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_complex_batch_fiedler_companion_f64( &
            batch=int(batch,c_int), &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=c_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_c(1,:,:,:),c_c(2,:,:,:),kind=dp)/=n_c)) error stop 4
    end block
    block
        ! matrix_fiedler_complex_batch.fiedler.
        integer, parameter :: batch=2
        integer, parameter :: n=3
        complex(dp) :: n_a(batch,n)
        real(c_double) :: c_a(2,batch,n)
        real(dp) :: n_f(batch,n,n)
        real(c_double) :: c_f(batch,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(-1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(7._dp,0._dp,dp) &
            ],shape(n_a))
        c_f=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call fiedler( &
            a=n_a, &
            f=n_f, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_fiedler_complex_batch_fiedler_f64( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            f=c_f, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) error stop 4
    end block
    block
        ! matrix_companion_integer.companion.
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        integer :: n_a(coefficients)
        real(dp) :: n_c(degree,degree)
        real(c_double) :: c_c(degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1, &
            -3, &
            2 &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_integer_companion_f64( &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_companion_integer.fiedler_companion.
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        integer :: n_a(coefficients)
        real(dp) :: n_c(degree,degree)
        real(c_double) :: c_c(degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1, &
            -3, &
            2 &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call fiedler_companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_integer_fiedler_companion_f64( &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_fiedler_integer.fiedler.
        integer, parameter :: n=3
        integer :: n_a(n)
        integer :: n_f(n,n)
        integer(c_int) :: c_f(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1, &
            2, &
            4 &
            ],shape(n_a))
        c_f=-71
        c_status=-71
        call fiedler( &
            a=n_a, &
            f=n_f, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_fiedler_integer_fiedler_i32( &
            n=int(n,c_int), &
            a=n_a, &
            f=c_f, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) error stop 4
    end block
    block
        ! matrix_companion_integer_batch.companion.
        integer, parameter :: batch=2
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        integer :: n_a(batch,coefficients)
        real(dp) :: n_c(batch,degree,degree)
        real(c_double) :: c_c(batch,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1, &
            2, &
            -3, &
            -4, &
            2, &
            -6 &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_integer_batch_companion_f64( &
            batch=int(batch,c_int), &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_companion_integer_batch.fiedler_companion.
        integer, parameter :: batch=2
        integer, parameter :: coefficients=3
        integer, parameter :: degree=2
        integer :: n_a(batch,coefficients)
        real(dp) :: n_c(batch,degree,degree)
        real(c_double) :: c_c(batch,degree,degree)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1, &
            2, &
            -3, &
            -4, &
            2, &
            -6 &
            ],shape(n_a))
        c_c=-71
        c_status=-71
        call fiedler_companion( &
            a=n_a, &
            c=n_c, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_companion_integer_batch_fiedler_companion_f64( &
            batch=int(batch,c_int), &
            coefficients=int(coefficients,c_int), &
            degree=int(degree,c_int), &
            a=n_a, &
            c=c_c, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_c/=n_c)) error stop 4
    end block
    block
        ! matrix_fiedler_integer_batch.fiedler.
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer :: n_a(batch,n)
        integer :: n_f(batch,n,n)
        integer(c_int) :: c_f(batch,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=reshape([ &
            1, &
            -1, &
            2, &
            3, &
            4, &
            7 &
            ],shape(n_a))
        c_f=-71
        c_status=-71
        call fiedler( &
            a=n_a, &
            f=n_f, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_fiedler_integer_batch_fiedler_i32( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            f=c_f, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) error stop 4
    end block
    block
        ! matrix_hankel_rr.hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        real(dp) :: n_c(n)
        real(dp) :: n_h(n,m)
        real(c_double) :: c_h(n,m)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        c_h=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        call hankel( &
            c=n_c, &
            h=n_h, &
            status=n_status, &
            r=n_r)
        if (n_status/=0) error stop 2
        call scifort_matrix_hankel_rr_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=n_c, &
            h=c_h, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_circulant_real.circulant.
        integer, parameter :: n=3
        real(dp) :: n_c(n)
        real(dp) :: n_a(n,n)
        real(c_double) :: c_a(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_c=reshape([ &
            2._dp, &
            1._dp, &
            0._dp &
            ],shape(n_c))
        c_a=-71
        c_status=-71
        call circulant( &
            c=n_c, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_real_circulant_f64( &
            n=int(n,c_int), &
            c=n_c, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_a/=n_a)) error stop 4
    end block
    block
        ! matrix_circulant_real.solve_circulant.
        integer, parameter :: n=3
        real(dp) :: n_c(n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        n_c=reshape([ &
            2._dp, &
            1._dp, &
            0._dp &
            ],shape(n_c))
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_real_solve_circulant_f64( &
            n=int(n,c_int), &
            c=n_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_circulant_real_matrix.solve_circulant.
        integer, parameter :: n=3
        integer, parameter :: b0=3
        integer, parameter :: b1=2
        integer, parameter :: x0=3
        integer, parameter :: x1=2
        real(dp) :: n_c(n)
        real(dp) :: n_b(b0,b1)
        real(dp) :: n_x(x0,x1)
        real(c_double) :: c_x(x0,x1)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        integer :: n_baxis
        integer :: n_outaxis
        n_c=reshape([ &
            2._dp, &
            1._dp, &
            0._dp &
            ],shape(n_c))
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        n_baxis=0
        n_outaxis=0
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_real_matrix_solve_circulant_f64( &
            n=int(n,c_int), &
            b0=int(b0,c_int), &
            b1=int(b1,c_int), &
            x0=int(x0,c_int), &
            x1=int(x1,c_int), &
            c=n_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int, &
            has_baxis=0_c_int, &
            baxis=n_baxis, &
            has_outaxis=0_c_int, &
            outaxis=n_outaxis)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_hankel_rc.hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        real(dp) :: n_c(n)
        complex(dp) :: n_h(n,m)
        real(c_double) :: c_h(2,n,m)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        c_h=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call hankel( &
            c=n_c, &
            h=n_h, &
            status=n_status, &
            r=n_r)
        if (n_status/=0) error stop 2
        call scifort_matrix_hankel_rc_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=n_c, &
            h=c_h, &
            status=c_status, &
            r=c_r)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_h(1,:,:),c_h(2,:,:),kind=dp)/=n_h)) error stop 4
    end block
    block
        ! matrix_circulant_rc.solve_circulant.
        integer, parameter :: n=3
        real(dp) :: n_c(n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        n_c=reshape([ &
            2._dp, &
            1._dp, &
            0._dp &
            ],shape(n_c))
        n_b=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_rc_solve_circulant_f64( &
            n=int(n,c_int), &
            c=n_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_circulant_rc_matrix.solve_circulant.
        integer, parameter :: n=3
        integer, parameter :: b0=3
        integer, parameter :: b1=2
        integer, parameter :: x0=3
        integer, parameter :: x1=2
        real(dp) :: n_c(n)
        complex(dp) :: n_b(b0,b1)
        real(c_double) :: c_b(2,b0,b1)
        complex(dp) :: n_x(x0,x1)
        real(c_double) :: c_x(2,x0,x1)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        integer :: n_baxis
        integer :: n_outaxis
        n_c=reshape([ &
            2._dp, &
            1._dp, &
            0._dp &
            ],shape(n_c))
        n_b=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp), &
            cmplx(6._dp,0._dp,dp) &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        n_baxis=0
        n_outaxis=0
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_rc_matrix_solve_circulant_f64( &
            n=int(n,c_int), &
            b0=int(b0,c_int), &
            b1=int(b1,c_int), &
            x0=int(x0,c_int), &
            x1=int(x1,c_int), &
            c=n_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int, &
            has_baxis=0_c_int, &
            baxis=n_baxis, &
            has_outaxis=0_c_int, &
            outaxis=n_outaxis)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_hankel_cr.hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_h(n,m)
        real(c_double) :: c_h(2,n,m)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        c_h=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        call hankel( &
            c=n_c, &
            h=n_h, &
            status=n_status, &
            r=n_r)
        if (n_status/=0) error stop 2
        call scifort_matrix_hankel_cr_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=c_c, &
            h=c_h, &
            status=c_status, &
            r=n_r)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_h(1,:,:),c_h(2,:,:),kind=dp)/=n_h)) error stop 4
    end block
    block
        ! matrix_circulant_cr.solve_circulant.
        integer, parameter :: n=3
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_b(n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_cr_solve_circulant_f64( &
            n=int(n,c_int), &
            c=c_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_circulant_cr_matrix.solve_circulant.
        integer, parameter :: n=3
        integer, parameter :: b0=3
        integer, parameter :: b1=2
        integer, parameter :: x0=3
        integer, parameter :: x1=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_b(b0,b1)
        complex(dp) :: n_x(x0,x1)
        real(c_double) :: c_x(2,x0,x1)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        integer :: n_baxis
        integer :: n_outaxis
        n_c=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        n_baxis=0
        n_outaxis=0
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_cr_matrix_solve_circulant_f64( &
            n=int(n,c_int), &
            b0=int(b0,c_int), &
            b1=int(b1,c_int), &
            x0=int(x0,c_int), &
            x1=int(x1,c_int), &
            c=c_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int, &
            has_baxis=0_c_int, &
            baxis=n_baxis, &
            has_outaxis=0_c_int, &
            outaxis=n_outaxis)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_hankel_cc.hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_h(n,m)
        real(c_double) :: c_h(2,n,m)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        c_h=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call hankel( &
            c=n_c, &
            h=n_h, &
            status=n_status, &
            r=n_r)
        if (n_status/=0) error stop 2
        call scifort_matrix_hankel_cc_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=c_c, &
            h=c_h, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_h(1,:,:),c_h(2,:,:),kind=dp)/=n_h)) error stop 4
    end block
    block
        ! matrix_circulant_complex.circulant.
        integer, parameter :: n=3
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_c=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        c_a=-71
        c_status=-71
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        call circulant( &
            c=n_c, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_complex_circulant_f64( &
            n=int(n,c_int), &
            c=c_c, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:),c_a(2,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_circulant_complex.solve_circulant.
        integer, parameter :: n=3
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        n_b=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_complex_solve_circulant_f64( &
            n=int(n,c_int), &
            c=c_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_circulant_complex_matrix.solve_circulant.
        integer, parameter :: n=3
        integer, parameter :: b0=3
        integer, parameter :: b1=2
        integer, parameter :: x0=3
        integer, parameter :: x1=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_b(b0,b1)
        real(c_double) :: c_b(2,b0,b1)
        complex(dp) :: n_x(x0,x1)
        real(c_double) :: c_x(2,x0,x1)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_singular
        real(dp) :: n_tol
        logical :: n_check_finite
        integer :: n_baxis
        integer :: n_outaxis
        n_c=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_c))
        n_b=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp), &
            cmplx(6._dp,0._dp,dp) &
            ],shape(n_b))
        c_x=-71
        c_status=-71
        n_singular='raise'
        n_tol=0._dp
        n_check_finite=.true.
        n_baxis=0
        n_outaxis=0
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call solve_circulant( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            singular=n_singular, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_circulant_complex_matrix_solve_circulant_f64( &
            n=int(n,c_int), &
            b0=int(b0,c_int), &
            b1=int(b1,c_int), &
            x0=int(x0,c_int), &
            x1=int(x1,c_int), &
            c=c_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            singular=0_c_int, &
            has_tol=0_c_int, &
            tol=n_tol, &
            check_finite=1_c_int, &
            has_baxis=0_c_int, &
            baxis=n_baxis, &
            has_outaxis=0_c_int, &
            outaxis=n_outaxis)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_leslie_rr.leslie.
        integer, parameter :: n=3
        integer, parameter :: survivors=2
        real(dp) :: n_f(n)
        real(dp) :: n_s(survivors)
        real(dp) :: n_a(n,n)
        real(c_double) :: c_a(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            1._dp, &
            3._dp, &
            5._dp &
            ],shape(n_f))
        n_s=reshape([ &
            2._dp, &
            4._dp &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_rr_leslie_f64( &
            n=int(n,c_int), &
            survivors=int(survivors,c_int), &
            f=n_f, &
            s=n_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_a/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_rc.leslie.
        integer, parameter :: n=3
        integer, parameter :: survivors=2
        real(dp) :: n_f(n)
        complex(dp) :: n_s(survivors)
        real(c_double) :: c_s(2,survivors)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            1._dp, &
            3._dp, &
            5._dp &
            ],shape(n_f))
        n_s=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        c_s(1,:)=real(n_s,dp)
        c_s(2,:)=aimag(n_s)
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_rc_leslie_f64( &
            n=int(n,c_int), &
            survivors=int(survivors,c_int), &
            f=n_f, &
            s=c_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:),c_a(2,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_cr.leslie.
        integer, parameter :: n=3
        integer, parameter :: survivors=2
        complex(dp) :: n_f(n)
        real(c_double) :: c_f(2,n)
        real(dp) :: n_s(survivors)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_f))
        n_s=reshape([ &
            2._dp, &
            4._dp &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        c_f(1,:)=real(n_f,dp)
        c_f(2,:)=aimag(n_f)
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_cr_leslie_f64( &
            n=int(n,c_int), &
            survivors=int(survivors,c_int), &
            f=c_f, &
            s=n_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:),c_a(2,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_cc.leslie.
        integer, parameter :: n=3
        integer, parameter :: survivors=2
        complex(dp) :: n_f(n)
        real(c_double) :: c_f(2,n)
        complex(dp) :: n_s(survivors)
        real(c_double) :: c_s(2,survivors)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_f))
        n_s=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        c_f(1,:)=real(n_f,dp)
        c_f(2,:)=aimag(n_f)
        c_s(1,:)=real(n_s,dp)
        c_s(2,:)=aimag(n_s)
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_cc_leslie_f64( &
            n=int(n,c_int), &
            survivors=int(survivors,c_int), &
            f=c_f, &
            s=c_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:),c_a(2,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_i32.leslie.
        integer, parameter :: n=3
        integer, parameter :: survivors=2
        integer(int32) :: n_f(n)
        integer(int32) :: n_s(survivors)
        integer(int32) :: n_a(n,n)
        integer(c_int32_t) :: c_a(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            1_int32, &
            3_int32, &
            5_int32 &
            ],shape(n_f))
        n_s=reshape([ &
            2_int32, &
            4_int32 &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_i32_leslie_i32( &
            n=int(n,c_int), &
            survivors=int(survivors,c_int), &
            f=n_f, &
            s=n_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_a/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_i64.leslie.
        integer, parameter :: n=3
        integer, parameter :: survivors=2
        integer(int64) :: n_f(n)
        integer(int64) :: n_s(survivors)
        integer(int64) :: n_a(n,n)
        integer(c_int64_t) :: c_a(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            1_int64, &
            3_int64, &
            5_int64 &
            ],shape(n_f))
        n_s=reshape([ &
            2_int64, &
            4_int64 &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_i64_leslie_i64( &
            n=int(n,c_int), &
            survivors=int(survivors,c_int), &
            f=n_f, &
            s=n_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_a/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_rr_batch.leslie.
        integer, parameter :: bf=1
        integer, parameter :: n=3
        integer, parameter :: bs=2
        integer, parameter :: survivors=2
        integer, parameter :: batch=2
        real(dp) :: n_f(bf,n)
        real(dp) :: n_s(bs,survivors)
        real(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(batch,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            1._dp, &
            3._dp, &
            5._dp &
            ],shape(n_f))
        n_s=reshape([ &
            2._dp, &
            2._dp, &
            4._dp, &
            4._dp &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_rr_batch_leslie_f64( &
            bf=int(bf,c_int), &
            n=int(n,c_int), &
            bs=int(bs,c_int), &
            survivors=int(survivors,c_int), &
            batch=int(batch,c_int), &
            f=n_f, &
            s=n_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_a/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_rc_batch.leslie.
        integer, parameter :: bf=1
        integer, parameter :: n=3
        integer, parameter :: bs=2
        integer, parameter :: survivors=2
        integer, parameter :: batch=2
        real(dp) :: n_f(bf,n)
        complex(dp) :: n_s(bs,survivors)
        real(c_double) :: c_s(2,bs,survivors)
        complex(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(2,batch,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            1._dp, &
            3._dp, &
            5._dp &
            ],shape(n_f))
        n_s=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        c_s(1,:,:)=real(n_s,dp)
        c_s(2,:,:)=aimag(n_s)
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_rc_batch_leslie_f64( &
            bf=int(bf,c_int), &
            n=int(n,c_int), &
            bs=int(bs,c_int), &
            survivors=int(survivors,c_int), &
            batch=int(batch,c_int), &
            f=n_f, &
            s=c_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:,:),c_a(2,:,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_cr_batch.leslie.
        integer, parameter :: bf=1
        integer, parameter :: n=3
        integer, parameter :: bs=2
        integer, parameter :: survivors=2
        integer, parameter :: batch=2
        complex(dp) :: n_f(bf,n)
        real(c_double) :: c_f(2,bf,n)
        real(dp) :: n_s(bs,survivors)
        complex(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(2,batch,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_f))
        n_s=reshape([ &
            2._dp, &
            2._dp, &
            4._dp, &
            4._dp &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        c_f(1,:,:)=real(n_f,dp)
        c_f(2,:,:)=aimag(n_f)
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_cr_batch_leslie_f64( &
            bf=int(bf,c_int), &
            n=int(n,c_int), &
            bs=int(bs,c_int), &
            survivors=int(survivors,c_int), &
            batch=int(batch,c_int), &
            f=c_f, &
            s=n_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:,:),c_a(2,:,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_leslie_cc_batch.leslie.
        integer, parameter :: bf=1
        integer, parameter :: n=3
        integer, parameter :: bs=2
        integer, parameter :: survivors=2
        integer, parameter :: batch=2
        complex(dp) :: n_f(bf,n)
        real(c_double) :: c_f(2,bf,n)
        complex(dp) :: n_s(bs,survivors)
        real(c_double) :: c_s(2,bs,survivors)
        complex(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(2,batch,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_f=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_f))
        n_s=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_s))
        c_a=-71
        c_status=-71
        c_f(1,:,:)=real(n_f,dp)
        c_f(2,:,:)=aimag(n_f)
        c_s(1,:,:)=real(n_s,dp)
        c_s(2,:,:)=aimag(n_s)
        call leslie( &
            f=n_f, &
            s=n_s, &
            a=n_a, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_leslie_cc_batch_leslie_f64( &
            bf=int(bf,c_int), &
            n=int(n,c_int), &
            bs=int(bs,c_int), &
            survivors=int(survivors,c_int), &
            batch=int(batch,c_int), &
            f=c_f, &
            s=c_s, &
            a=c_a, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_a(1,:,:,:),c_a(2,:,:,:),kind=dp)/=n_a)) error stop 4
    end block
    block
        ! matrix_helmert.helmert.
        integer, parameter :: rows=2
        integer, parameter :: order=3
        integer :: n_n
        real(dp) :: n_h(rows,order)
        real(c_double) :: c_h(rows,order)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_full
        n_n=3
        c_h=-71
        c_status=-71
        n_full=.false.
        call helmert( &
            n=n_n, &
            h=n_h, &
            status=n_status, &
            full=n_full)
        if (n_status/=0) error stop 2
        call scifort_matrix_helmert_helmert_f64( &
            rows=int(rows,c_int), &
            order=int(order,c_int), &
            n=n_n, &
            h=c_h, &
            status=c_status, &
            full=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) error stop 4
    end block
    block
        ! matrix_convolution_real.convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: rows=5
        integer, parameter :: cols=3
        real(dp) :: n_a(m)
        real(dp) :: n_matrix(rows,cols)
        real(c_double) :: c_matrix(rows,cols)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_a))
        c_matrix=-71
        c_status=-71
        n_mode='full'
        call convolution_matrix( &
            a=n_a, &
            matrix=n_matrix, &
            status=n_status, &
            mode=n_mode)
        if (n_status/=0) error stop 2
        call scifort_matrix_convolution_real_convolution_matrix_f64( &
            m=int(m,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            a=n_a, &
            matrix=c_matrix, &
            status=c_status, &
            mode=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_matrix/=n_matrix)) error stop 4
    end block
    block
        ! matrix_convolution_real_batch.convolution_matrix.
        integer, parameter :: batch=2
        integer, parameter :: m=3
        integer, parameter :: rows=5
        integer, parameter :: cols=3
        real(dp) :: n_a(batch,m)
        real(dp) :: n_matrix(batch,rows,cols)
        real(c_double) :: c_matrix(batch,rows,cols)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        n_a=reshape([ &
            1._dp, &
            1._dp, &
            2._dp, &
            2._dp, &
            3._dp, &
            3._dp &
            ],shape(n_a))
        c_matrix=-71
        c_status=-71
        n_mode='full'
        call convolution_matrix( &
            a=n_a, &
            matrix=n_matrix, &
            status=n_status, &
            mode=n_mode)
        if (n_status/=0) error stop 2
        call scifort_matrix_convolution_real_batch_convolution_matrix_f64( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            a=n_a, &
            matrix=c_matrix, &
            status=c_status, &
            mode=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_matrix/=n_matrix)) error stop 4
    end block
    block
        ! matrix_convolution_complex.convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: rows=5
        integer, parameter :: cols=3
        complex(dp) :: n_a(m)
        real(c_double) :: c_a(2,m)
        complex(dp) :: n_matrix(rows,cols)
        real(c_double) :: c_matrix(2,rows,cols)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_a))
        c_matrix=-71
        c_status=-71
        n_mode='full'
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        call convolution_matrix( &
            a=n_a, &
            matrix=n_matrix, &
            status=n_status, &
            mode=n_mode)
        if (n_status/=0) error stop 2
        call scifort_matrix_convolution_complex_convolution_matrix_f64( &
            m=int(m,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            a=c_a, &
            matrix=c_matrix, &
            status=c_status, &
            mode=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_matrix(1,:,:),c_matrix(2,:,:),kind=dp)/=n_matrix)) error stop 4
    end block
    block
        ! matrix_convolution_complex_batch.convolution_matrix.
        integer, parameter :: batch=2
        integer, parameter :: m=3
        integer, parameter :: rows=5
        integer, parameter :: cols=3
        complex(dp) :: n_a(batch,m)
        real(c_double) :: c_a(2,batch,m)
        complex(dp) :: n_matrix(batch,rows,cols)
        real(c_double) :: c_matrix(2,batch,rows,cols)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_a))
        c_matrix=-71
        c_status=-71
        n_mode='full'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call convolution_matrix( &
            a=n_a, &
            matrix=n_matrix, &
            status=n_status, &
            mode=n_mode)
        if (n_status/=0) error stop 2
        call scifort_matrix_convolution_complex_batch_convolution_matrix_f64( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            a=c_a, &
            matrix=c_matrix, &
            status=c_status, &
            mode=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_matrix(1,:,:,:),c_matrix(2,:,:,:),kind=dp)/=n_matrix)) error stop 4
    end block
    block
        ! matrix_convolution_integer.convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: rows=5
        integer, parameter :: cols=3
        integer :: n_a(m)
        integer :: n_matrix(rows,cols)
        integer(c_int) :: c_matrix(rows,cols)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        n_a=reshape([ &
            1, &
            2, &
            3 &
            ],shape(n_a))
        c_matrix=-71
        c_status=-71
        n_mode='full'
        call convolution_matrix( &
            a=n_a, &
            matrix=n_matrix, &
            status=n_status, &
            mode=n_mode)
        if (n_status/=0) error stop 2
        call scifort_matrix_convolution_integer_convolution_matrix_i32( &
            m=int(m,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            a=n_a, &
            matrix=c_matrix, &
            status=c_status, &
            mode=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_matrix/=n_matrix)) error stop 4
    end block
    block
        ! matrix_convolution_integer_batch.convolution_matrix.
        integer, parameter :: batch=2
        integer, parameter :: m=3
        integer, parameter :: rows=5
        integer, parameter :: cols=3
        integer :: n_a(batch,m)
        integer :: n_matrix(batch,rows,cols)
        integer(c_int) :: c_matrix(batch,rows,cols)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        n_a=reshape([ &
            1, &
            1, &
            2, &
            2, &
            3, &
            3 &
            ],shape(n_a))
        c_matrix=-71
        c_status=-71
        n_mode='full'
        call convolution_matrix( &
            a=n_a, &
            matrix=n_matrix, &
            status=n_status, &
            mode=n_mode)
        if (n_status/=0) error stop 2
        call scifort_matrix_convolution_integer_batch_convolution_matrix_i32( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            rows=int(rows,c_int), &
            cols=int(cols,c_int), &
            a=n_a, &
            matrix=c_matrix, &
            status=c_status, &
            mode=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_matrix/=n_matrix)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_rr.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        real(dp) :: n_c(n)
        real(dp) :: n_x(m)
        real(dp) :: n_y(n)
        real(c_double) :: c_y(n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_rr_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=n_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_y/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_rr_matrix.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        real(dp) :: n_c(n)
        real(dp) :: n_x(m,nrhs)
        real(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_rr_matrix_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=n_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_y/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_rc.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        real(dp) :: n_c(n)
        complex(dp) :: n_x(m)
        real(c_double) :: c_x(2,m)
        complex(dp) :: n_y(n)
        real(c_double) :: c_y(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        c_x(1,:)=real(n_x,dp)
        c_x(2,:)=aimag(n_x)
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_rc_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=n_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_rc_matrix.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        real(dp) :: n_c(n)
        complex(dp) :: n_x(m,nrhs)
        real(c_double) :: c_x(2,m,nrhs)
        complex(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(2,n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_rc_matrix_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=n_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_cr.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_x(m)
        complex(dp) :: n_y(n)
        real(c_double) :: c_y(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_cr_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=c_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_cr_matrix.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_x(m,nrhs)
        complex(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(2,n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_cr_matrix_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=c_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_cc.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_x(m)
        real(c_double) :: c_x(2,m)
        complex(dp) :: n_y(n)
        real(c_double) :: c_y(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_x(1,:)=real(n_x,dp)
        c_x(2,:)=aimag(n_x)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_cc_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=c_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_toeplitz_cc_matrix.matmul_toeplitz.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_x(m,nrhs)
        real(c_double) :: c_x(2,m,nrhs)
        complex(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(2,n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_toeplitz( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_toeplitz_cc_matrix_matmul_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=c_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_rr.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        real(dp) :: n_c(n)
        real(dp) :: n_x(m)
        real(dp) :: n_y(n)
        real(c_double) :: c_y(n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_rr_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=n_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_y/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_rr_matrix.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        real(dp) :: n_c(n)
        real(dp) :: n_x(m,nrhs)
        real(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_rr_matrix_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=n_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_y/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_rc.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        real(dp) :: n_c(n)
        complex(dp) :: n_x(m)
        real(c_double) :: c_x(2,m)
        complex(dp) :: n_y(n)
        real(c_double) :: c_y(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        c_x(1,:)=real(n_x,dp)
        c_x(2,:)=aimag(n_x)
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_rc_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=n_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_rc_matrix.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        real(dp) :: n_c(n)
        complex(dp) :: n_x(m,nrhs)
        real(c_double) :: c_x(2,m,nrhs)
        complex(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(2,n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        logical :: n_check_finite
        n_c=reshape([ &
            1._dp, &
            2._dp, &
            4._dp &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            99._dp, &
            5._dp &
            ],shape(n_r))
        n_check_finite=.true.
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_rc_matrix_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=n_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_cr.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_x(m)
        complex(dp) :: n_y(n)
        real(c_double) :: c_y(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_cr_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=c_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_cr_matrix.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_x(m,nrhs)
        complex(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(2,n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_cr_matrix_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=c_c, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_cc.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_x(m)
        real(c_double) :: c_x(2,m)
        complex(dp) :: n_y(n)
        real(c_double) :: c_y(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_x(1,:)=real(n_x,dp)
        c_x(2,:)=aimag(n_x)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_cc_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=c_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_hankel_cc_matrix.matmul_hankel.
        integer, parameter :: n=3
        integer, parameter :: m=2
        integer, parameter :: nrhs=2
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_x(m,nrhs)
        real(c_double) :: c_x(2,m,nrhs)
        complex(dp) :: n_y(n,nrhs)
        real(c_double) :: c_y(2,n,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        logical :: n_check_finite
        n_c=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_c))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_r=reshape([ &
            cmplx(99._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp) &
            ],shape(n_r))
        n_check_finite=.true.
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call matmul_hankel( &
            c=n_c, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_hankel_cc_matrix_matmul_hankel_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            nrhs=int(nrhs,c_int), &
            c=c_c, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_rr.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: rows=5
        real(dp) :: n_a(m)
        real(dp) :: n_x(n)
        real(dp) :: n_y(rows)
        real(c_double) :: c_y(rows)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_a))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_rr_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rows=int(rows,c_int), &
            a=n_a, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_y/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_rr_matrix.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: nrhs=2
        integer, parameter :: rows=5
        real(dp) :: n_a(m)
        real(dp) :: n_x(n,nrhs)
        real(dp) :: n_y(rows,nrhs)
        real(c_double) :: c_y(rows,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_a))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_rr_matrix_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            rows=int(rows,c_int), &
            a=n_a, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_y/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_rc.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: rows=5
        real(dp) :: n_a(m)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        complex(dp) :: n_y(rows)
        real(c_double) :: c_y(2,rows)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_a))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        c_x(1,:)=real(n_x,dp)
        c_x(2,:)=aimag(n_x)
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_rc_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rows=int(rows,c_int), &
            a=n_a, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_rc_matrix.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: nrhs=2
        integer, parameter :: rows=5
        real(dp) :: n_a(m)
        complex(dp) :: n_x(n,nrhs)
        real(c_double) :: c_x(2,n,nrhs)
        complex(dp) :: n_y(rows,nrhs)
        real(c_double) :: c_y(2,rows,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_a))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp), &
            cmplx(6._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_rc_matrix_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            rows=int(rows,c_int), &
            a=n_a, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_cr.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: rows=5
        complex(dp) :: n_a(m)
        real(c_double) :: c_a(2,m)
        real(dp) :: n_x(n)
        complex(dp) :: n_y(rows)
        real(c_double) :: c_y(2,rows)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_a))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_cr_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rows=int(rows,c_int), &
            a=c_a, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_cr_matrix.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: nrhs=2
        integer, parameter :: rows=5
        complex(dp) :: n_a(m)
        real(c_double) :: c_a(2,m)
        real(dp) :: n_x(n,nrhs)
        complex(dp) :: n_y(rows,nrhs)
        real(c_double) :: c_y(2,rows,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_a))
        n_x=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_cr_matrix_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            rows=int(rows,c_int), &
            a=c_a, &
            x=n_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_cc.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: rows=5
        complex(dp) :: n_a(m)
        real(c_double) :: c_a(2,m)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        complex(dp) :: n_y(rows)
        real(c_double) :: c_y(2,rows)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_a))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        c_x(1,:)=real(n_x,dp)
        c_x(2,:)=aimag(n_x)
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_cc_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            rows=int(rows,c_int), &
            a=c_a, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:),c_y(2,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_mm_conv_cc_matrix.matmul_convolution_matrix.
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer, parameter :: nrhs=2
        integer, parameter :: rows=5
        complex(dp) :: n_a(m)
        real(c_double) :: c_a(2,m)
        complex(dp) :: n_x(n,nrhs)
        real(c_double) :: c_x(2,n,nrhs)
        complex(dp) :: n_y(rows,nrhs)
        real(c_double) :: c_y(2,rows,nrhs)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=16) :: n_mode
        logical :: n_check_finite
        n_a=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp) &
            ],shape(n_a))
        n_x=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(5._dp,0._dp,dp), &
            cmplx(6._dp,0._dp,dp) &
            ],shape(n_x))
        c_y=-71
        c_status=-71
        n_mode='full'
        n_check_finite=.true.
        c_a(1,:)=real(n_a,dp)
        c_a(2,:)=aimag(n_a)
        c_x(1,:,:)=real(n_x,dp)
        c_x(2,:,:)=aimag(n_x)
        call matmul_convolution_matrix( &
            a=n_a, &
            x=n_x, &
            y=n_y, &
            status=n_status, &
            mode=n_mode, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_matrix_mm_conv_cc_matrix_matmul_convolution_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            rows=int(rows,c_int), &
            a=c_a, &
            x=c_x, &
            y=c_y, &
            status=c_status, &
            mode=0_c_int, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_y(1,:,:),c_y(2,:,:),kind=dp)/=n_y)) error stop 4
    end block
    block
        ! matrix_convolution_geometry.convolution_rows.
        integer :: n_m
        integer :: n_n
        character(len=16) :: n_mode
        integer :: n_rows
        integer(c_int) :: c_rows
        integer :: n_status
        integer(c_int) :: c_status
        n_m=3
        n_n=3
        n_mode='full'
        c_rows=-71
        c_status=-71
        call convolution_rows( &
            m=n_m, &
            n=n_n, &
            mode=n_mode, &
            rows=n_rows, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_convolution_geometry_convolution_rows_f64( &
            m=n_m, &
            n=n_n, &
            mode=0_c_int, &
            rows=c_rows, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (c_rows/=n_rows) error stop 4
    end block
    print *, 'Structured matrices native/C agreement passed for 86 methods'
end program
