! SPDX-License-Identifier: MIT
program structure_solve_agreement
    use iso_c_binding, only: c_int,c_double,c_int32_t,c_int64_t
    use scifort_kinds, only: dp
    use iso_fortran_env, only: int32,int64
    use scifort_linalg_structure, only: bandwidth,issymmetric,ishermitian
    use scifort_linalg_indefinite_solve, only: ldl_solve,solve_indefinite
    use scifort_linalg_banded_tridiagonal, only: band_to_tridiagonal
    use scifort_c_api_generated_matrix_inspect_i32, only: &
        scifort_matrix_inspect_i32_bandwidth
    use scifort_c_api_generated_matrix_inspect_i32, only: &
        scifort_matrix_inspect_i32_issymmetric
    use scifort_c_api_generated_matrix_inspect_i32, only: &
        scifort_matrix_inspect_i32_ishermitian
    use scifort_c_api_generated_matrix_inspect_i32_batch, only: &
        scifort_matrix_inspect_i32_batch_bandwidth
    use scifort_c_api_generated_matrix_inspect_i32_batch, only: &
        scifort_matrix_inspect_i32_batch_issymmetric
    use scifort_c_api_generated_matrix_inspect_i32_batch, only: &
        scifort_matrix_inspect_i32_batch_ishermitian
    use scifort_c_api_generated_matrix_inspect_i64, only: &
        scifort_matrix_inspect_i64_bandwidth
    use scifort_c_api_generated_matrix_inspect_i64, only: &
        scifort_matrix_inspect_i64_issymmetric
    use scifort_c_api_generated_matrix_inspect_i64, only: &
        scifort_matrix_inspect_i64_ishermitian
    use scifort_c_api_generated_matrix_inspect_i64_batch, only: &
        scifort_matrix_inspect_i64_batch_bandwidth
    use scifort_c_api_generated_matrix_inspect_i64_batch, only: &
        scifort_matrix_inspect_i64_batch_issymmetric
    use scifort_c_api_generated_matrix_inspect_i64_batch, only: &
        scifort_matrix_inspect_i64_batch_ishermitian
    use scifort_c_api_generated_matrix_inspect_r, only: &
        scifort_matrix_inspect_r_bandwidth
    use scifort_c_api_generated_matrix_inspect_r, only: &
        scifort_matrix_inspect_r_issymmetric
    use scifort_c_api_generated_matrix_inspect_r, only: &
        scifort_matrix_inspect_r_ishermitian
    use scifort_c_api_generated_matrix_inspect_r_batch, only: &
        scifort_matrix_inspect_r_batch_bandwidth
    use scifort_c_api_generated_matrix_inspect_r_batch, only: &
        scifort_matrix_inspect_r_batch_issymmetric
    use scifort_c_api_generated_matrix_inspect_r_batch, only: &
        scifort_matrix_inspect_r_batch_ishermitian
    use scifort_c_api_generated_matrix_inspect_c, only: &
        scifort_matrix_inspect_c_bandwidth
    use scifort_c_api_generated_matrix_inspect_c, only: &
        scifort_matrix_inspect_c_issymmetric
    use scifort_c_api_generated_matrix_inspect_c, only: &
        scifort_matrix_inspect_c_ishermitian
    use scifort_c_api_generated_matrix_inspect_c_batch, only: &
        scifort_matrix_inspect_c_batch_bandwidth
    use scifort_c_api_generated_matrix_inspect_c_batch, only: &
        scifort_matrix_inspect_c_batch_issymmetric
    use scifort_c_api_generated_matrix_inspect_c_batch, only: &
        scifort_matrix_inspect_c_batch_ishermitian
    use scifort_c_api_generated_indefinite_real_matrix, only: &
        scifort_indefinite_real_matrix_ldl_solve
    use scifort_c_api_generated_indefinite_real_matrix, only: &
        scifort_indefinite_real_matrix_solve_indefinite
    use scifort_c_api_generated_indefinite_real_vector, only: &
        scifort_indefinite_real_vector_ldl_solve
    use scifort_c_api_generated_indefinite_real_vector, only: &
        scifort_indefinite_real_vector_solve_indefinite
    use scifort_c_api_generated_band_reduce_real, only: &
        scifort_band_reduce_real_band_to_tridiagonal
    use scifort_c_api_generated_indefinite_complex_matrix, only: &
        scifort_indefinite_complex_matrix_ldl_solve
    use scifort_c_api_generated_indefinite_complex_matrix, only: &
        scifort_indefinite_complex_matrix_solve_indefinite
    use scifort_c_api_generated_indefinite_complex_vector, only: &
        scifort_indefinite_complex_vector_ldl_solve
    use scifort_c_api_generated_indefinite_complex_vector, only: &
        scifort_indefinite_complex_vector_solve_indefinite
    use scifort_c_api_generated_band_reduce_complex, only: &
        scifort_band_reduce_complex_band_to_tridiagonal
    implicit none
    block
        ! matrix_inspect_i32.bandwidth
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int32) :: n_a(m,n)
        integer(c_int32_t) :: c_a(m,n)
        integer :: n_lower
        integer(c_int) :: c_lower
        integer :: n_upper
        integer(c_int) :: c_upper
        n_a=reshape([ &
            2_c_int32_t, &
            1_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            3_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            4_c_int32_t &
            ],shape(n_a))
        c_a=n_a
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i32_bandwidth( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(n_lower/=c_lower) error stop 3
        if(n_upper/=c_upper) error stop 3
    end block
    block
        ! matrix_inspect_i32.issymmetric
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int32) :: n_a(n,n)
        integer(c_int32_t) :: c_a(n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            2_c_int32_t, &
            1_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            3_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            4_c_int32_t &
            ],shape(n_a))
        c_a=n_a
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i32_issymmetric( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_i32.ishermitian
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int32) :: n_a(n,n)
        integer(c_int32_t) :: c_a(n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            2_c_int32_t, &
            1_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            3_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            4_c_int32_t &
            ],shape(n_a))
        c_a=n_a
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i32_ishermitian( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_i32_batch.bandwidth
        integer, parameter :: batch=2
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int32) :: n_a(batch,m,n)
        integer(c_int32_t) :: c_a(batch,m,n)
        integer :: n_lower(batch)
        integer(c_int) :: c_lower(batch)
        integer :: n_upper(batch)
        integer(c_int) :: c_upper(batch)
        n_a=reshape([ &
            2_c_int32_t, &
            2_c_int32_t, &
            1_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            1_c_int32_t, &
            1_c_int32_t, &
            3_c_int32_t, &
            3_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            4_c_int32_t, &
            4_c_int32_t &
            ],shape(n_a))
        c_a=n_a
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i32_batch_bandwidth( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_lower/=c_lower)) error stop 3
        if(any(n_upper/=c_upper)) error stop 3
    end block
    block
        ! matrix_inspect_i32_batch.issymmetric
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int32) :: n_a(batch,n,n)
        integer(c_int32_t) :: c_a(batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            2_c_int32_t, &
            2_c_int32_t, &
            1_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            1_c_int32_t, &
            1_c_int32_t, &
            3_c_int32_t, &
            3_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            4_c_int32_t, &
            4_c_int32_t &
            ],shape(n_a))
        c_a=n_a
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i32_batch_issymmetric( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! matrix_inspect_i32_batch.ishermitian
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int32) :: n_a(batch,n,n)
        integer(c_int32_t) :: c_a(batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            2_c_int32_t, &
            2_c_int32_t, &
            1_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            1_c_int32_t, &
            1_c_int32_t, &
            3_c_int32_t, &
            3_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            0_c_int32_t, &
            1_c_int32_t, &
            4_c_int32_t, &
            4_c_int32_t &
            ],shape(n_a))
        c_a=n_a
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i32_batch_ishermitian( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! matrix_inspect_i64.bandwidth
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int64) :: n_a(m,n)
        integer(c_int64_t) :: c_a(m,n)
        integer :: n_lower
        integer(c_int) :: c_lower
        integer :: n_upper
        integer(c_int) :: c_upper
        n_a=reshape([ &
            2_c_int64_t, &
            9007199254740994_c_int64_t, &
            0_c_int64_t, &
            9007199254740993_c_int64_t, &
            3_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            4_c_int64_t &
            ],shape(n_a))
        c_a=n_a
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i64_bandwidth( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(n_lower/=c_lower) error stop 3
        if(n_upper/=c_upper) error stop 3
    end block
    block
        ! matrix_inspect_i64.issymmetric
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int64) :: n_a(n,n)
        integer(c_int64_t) :: c_a(n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            2_c_int64_t, &
            9007199254740994_c_int64_t, &
            0_c_int64_t, &
            9007199254740993_c_int64_t, &
            3_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            4_c_int64_t &
            ],shape(n_a))
        c_a=n_a
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i64_issymmetric( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_i64.ishermitian
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int64) :: n_a(n,n)
        integer(c_int64_t) :: c_a(n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            2_c_int64_t, &
            9007199254740994_c_int64_t, &
            0_c_int64_t, &
            9007199254740993_c_int64_t, &
            3_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            4_c_int64_t &
            ],shape(n_a))
        c_a=n_a
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i64_ishermitian( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_i64_batch.bandwidth
        integer, parameter :: batch=2
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int64) :: n_a(batch,m,n)
        integer(c_int64_t) :: c_a(batch,m,n)
        integer :: n_lower(batch)
        integer(c_int) :: c_lower(batch)
        integer :: n_upper(batch)
        integer(c_int) :: c_upper(batch)
        n_a=reshape([ &
            2_c_int64_t, &
            2_c_int64_t, &
            9007199254740994_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            1_c_int64_t, &
            9007199254740993_c_int64_t, &
            1_c_int64_t, &
            3_c_int64_t, &
            3_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            1_c_int64_t, &
            4_c_int64_t, &
            4_c_int64_t &
            ],shape(n_a))
        c_a=n_a
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i64_batch_bandwidth( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_lower/=c_lower)) error stop 3
        if(any(n_upper/=c_upper)) error stop 3
    end block
    block
        ! matrix_inspect_i64_batch.issymmetric
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int64) :: n_a(batch,n,n)
        integer(c_int64_t) :: c_a(batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            2_c_int64_t, &
            2_c_int64_t, &
            9007199254740994_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            1_c_int64_t, &
            9007199254740993_c_int64_t, &
            1_c_int64_t, &
            3_c_int64_t, &
            3_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            1_c_int64_t, &
            4_c_int64_t, &
            4_c_int64_t &
            ],shape(n_a))
        c_a=n_a
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i64_batch_issymmetric( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! matrix_inspect_i64_batch.ishermitian
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        integer(int64) :: n_a(batch,n,n)
        integer(c_int64_t) :: c_a(batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            2_c_int64_t, &
            2_c_int64_t, &
            9007199254740994_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            1_c_int64_t, &
            9007199254740993_c_int64_t, &
            1_c_int64_t, &
            3_c_int64_t, &
            3_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            0_c_int64_t, &
            1_c_int64_t, &
            4_c_int64_t, &
            4_c_int64_t &
            ],shape(n_a))
        c_a=n_a
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_i64_batch_ishermitian( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! matrix_inspect_r.bandwidth
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(m,n)
        real(c_double) :: c_a(m,n)
        integer :: n_lower
        integer(c_int) :: c_lower
        integer :: n_upper
        integer(c_int) :: c_upper
        n_a=reshape([ &
            2._dp, &
            1._dp, &
            0._dp, &
            1._dp, &
            3._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            4._dp &
            ],shape(n_a))
        c_a=n_a
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_r_bandwidth( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(n_lower/=c_lower) error stop 3
        if(n_upper/=c_upper) error stop 3
    end block
    block
        ! matrix_inspect_r.issymmetric
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(n,n)
        real(c_double) :: c_a(n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            2._dp, &
            1._dp, &
            0._dp, &
            1._dp, &
            3._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            4._dp &
            ],shape(n_a))
        c_a=n_a
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_r_issymmetric( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_r.ishermitian
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(n,n)
        real(c_double) :: c_a(n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            2._dp, &
            1._dp, &
            0._dp, &
            1._dp, &
            3._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            4._dp &
            ],shape(n_a))
        c_a=n_a
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_r_ishermitian( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_r_batch.bandwidth
        integer, parameter :: batch=2
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(batch,m,n)
        real(c_double) :: c_a(batch,m,n)
        integer :: n_lower(batch)
        integer(c_int) :: c_lower(batch)
        integer :: n_upper(batch)
        integer(c_int) :: c_upper(batch)
        n_a=reshape([ &
            2._dp, &
            2._dp, &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            1._dp, &
            3._dp, &
            3._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            4._dp, &
            4._dp &
            ],shape(n_a))
        c_a=n_a
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_r_batch_bandwidth( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_lower/=c_lower)) error stop 3
        if(any(n_upper/=c_upper)) error stop 3
    end block
    block
        ! matrix_inspect_r_batch.issymmetric
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            2._dp, &
            2._dp, &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            1._dp, &
            3._dp, &
            3._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            4._dp, &
            4._dp &
            ],shape(n_a))
        c_a=n_a
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_r_batch_issymmetric( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! matrix_inspect_r_batch.ishermitian
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        real(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            2._dp, &
            2._dp, &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            1._dp, &
            1._dp, &
            3._dp, &
            3._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            0._dp, &
            1._dp, &
            4._dp, &
            4._dp &
            ],shape(n_a))
        c_a=n_a
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_r_batch_ishermitian( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! matrix_inspect_c.bandwidth
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer :: n_lower
        integer(c_int) :: c_lower
        integer :: n_upper
        integer(c_int) :: c_upper
        n_a=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_c_bandwidth( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(n_lower/=c_lower) error stop 3
        if(n_upper/=c_upper) error stop 3
    end block
    block
        ! matrix_inspect_c.issymmetric
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_c_issymmetric( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_c.ishermitian
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        logical :: n_result_value
        integer(c_int) :: c_result_value
        n_a=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_c_ishermitian( &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(c_result_value/=merge(1_c_int,0_c_int,n_result_value)) error stop 3
    end block
    block
        ! matrix_inspect_c_batch.bandwidth
        integer, parameter :: batch=2
        integer, parameter :: m=3
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(batch,m,n)
        real(c_double) :: c_a(2,batch,m,n)
        integer :: n_lower(batch)
        integer(c_int) :: c_lower(batch)
        integer :: n_upper(batch)
        integer(c_int) :: c_upper(batch)
        n_a=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        call bandwidth( &
            a=n_a, &
            lower=n_lower, &
            upper=n_upper, &
            status=status)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_c_batch_bandwidth( &
            batch=int(batch,c_int), &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            lower=c_lower, &
            upper=c_upper, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_lower/=c_lower)) error stop 3
        if(any(n_upper/=c_upper)) error stop 3
    end block
    block
        ! matrix_inspect_c_batch.issymmetric
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(2,batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        call issymmetric( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_c_batch_issymmetric( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! matrix_inspect_c_batch.ishermitian
        integer, parameter :: batch=2
        integer, parameter :: n=3
        integer(c_int) :: status
        complex(dp) :: n_a(batch,n,n)
        real(c_double) :: c_a(2,batch,n,n)
        logical :: n_result_value(batch)
        integer(c_int) :: c_result_value(batch)
        n_a=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp), &
            cmplx(4._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        call ishermitian( &
            a=n_a, &
            result_value=n_result_value, &
            status=status, &
            atol=0._dp, &
            rtol=0._dp)
        if(status/=0) error stop 1
        call scifort_matrix_inspect_c_batch_ishermitian( &
            batch=int(batch,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            result_value=c_result_value, &
            status=status, &
            has_atol=1_c_int, &
            atol=0._dp, &
            has_rtol=1_c_int, &
            rtol=0._dp)
        if(status/=0) error stop 2
        if(any(c_result_value/=merge(1_c_int,0_c_int,n_result_value))) error stop 3
    end block
    block
        ! indefinite_real_matrix.ldl_solve
        integer, parameter :: n=2
        integer, parameter :: nrhs=2
        integer(c_int) :: status
        real(dp) :: n_b(n,nrhs)
        real(c_double) :: c_b(n,nrhs)
        real(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(n,n)
        real(dp) :: n_d(n,n)
        real(c_double) :: c_d(n,n)
        integer :: n_perm(n)
        integer(c_int) :: c_perm(n)
        real(dp) :: n_x(n,nrhs)
        real(c_double) :: c_x(n,nrhs)
        n_b=reshape([ &
            2._dp, &
            1._dp, &
            4._dp, &
            2._dp &
            ],shape(n_b))
        c_b=n_b
        n_lu=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp &
            ],shape(n_lu))
        c_lu=n_lu
        n_d=reshape([ &
            0._dp, &
            1._dp, &
            1._dp, &
            0._dp &
            ],shape(n_d))
        c_d=n_d
        n_perm=reshape([ &
            1_c_int, &
            2_c_int &
            ],shape(n_perm))
        c_perm=n_perm
        call ldl_solve( &
            lu=n_lu, &
            d=n_d, &
            perm=n_perm, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_real_matrix_ldl_solve( &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            lu=c_lu, &
            d=c_d, &
            perm=c_perm, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=c_x)) error stop 3
    end block
    block
        ! indefinite_real_matrix.solve_indefinite
        integer, parameter :: n=2
        integer, parameter :: nrhs=2
        integer(c_int) :: status
        real(dp) :: n_b(n,nrhs)
        real(c_double) :: c_b(n,nrhs)
        real(dp) :: n_a(n,n)
        real(c_double) :: c_a(n,n)
        real(dp) :: n_x(n,nrhs)
        real(c_double) :: c_x(n,nrhs)
        n_b=reshape([ &
            2._dp, &
            1._dp, &
            4._dp, &
            2._dp &
            ],shape(n_b))
        c_b=n_b
        n_a=reshape([ &
            0._dp, &
            1._dp, &
            1._dp, &
            0._dp &
            ],shape(n_a))
        c_a=n_a
        call solve_indefinite( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_real_matrix_solve_indefinite( &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            a=c_a, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=c_x)) error stop 3
    end block
    block
        ! indefinite_real_vector.ldl_solve
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_b(n)
        real(c_double) :: c_b(n)
        real(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(n,n)
        real(dp) :: n_d(n,n)
        real(c_double) :: c_d(n,n)
        integer :: n_perm(n)
        integer(c_int) :: c_perm(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        n_b=reshape([ &
            2._dp, &
            1._dp &
            ],shape(n_b))
        c_b=n_b
        n_lu=reshape([ &
            1._dp, &
            0._dp, &
            0._dp, &
            1._dp &
            ],shape(n_lu))
        c_lu=n_lu
        n_d=reshape([ &
            0._dp, &
            1._dp, &
            1._dp, &
            0._dp &
            ],shape(n_d))
        c_d=n_d
        n_perm=reshape([ &
            1_c_int, &
            2_c_int &
            ],shape(n_perm))
        c_perm=n_perm
        call ldl_solve( &
            lu=n_lu, &
            d=n_d, &
            perm=n_perm, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_real_vector_ldl_solve( &
            n=int(n,c_int), &
            lu=c_lu, &
            d=c_d, &
            perm=c_perm, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=c_x)) error stop 3
    end block
    block
        ! indefinite_real_vector.solve_indefinite
        integer, parameter :: n=2
        integer(c_int) :: status
        real(dp) :: n_b(n)
        real(c_double) :: c_b(n)
        real(dp) :: n_a(n,n)
        real(c_double) :: c_a(n,n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        n_b=reshape([ &
            2._dp, &
            1._dp &
            ],shape(n_b))
        c_b=n_b
        n_a=reshape([ &
            0._dp, &
            1._dp, &
            1._dp, &
            0._dp &
            ],shape(n_a))
        c_a=n_a
        call solve_indefinite( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_real_vector_solve_indefinite( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=c_x)) error stop 3
    end block
    block
        ! band_reduce_real.band_to_tridiagonal
        integer, parameter :: ld=2
        integer, parameter :: n=2
        integer, parameter :: ne=1
        integer(c_int) :: status
        real(dp) :: n_ab(ld,n)
        real(c_double) :: c_ab(ld,n)
        real(dp) :: n_d(n)
        real(c_double) :: c_d(n)
        real(dp) :: n_e(ne)
        real(c_double) :: c_e(ne)
        real(dp) :: n_q(n,n)
        real(c_double) :: c_q(n,n)
        n_ab=reshape([ &
            2._dp, &
            1._dp, &
            3._dp, &
            0._dp &
            ],shape(n_ab))
        c_ab=n_ab
        call band_to_tridiagonal( &
            ab=n_ab, &
            d=n_d, &
            e=n_e, &
            status=status, &
            q=n_q, &
            lower=.true.)
        if(status/=0) error stop 1
        call scifort_band_reduce_real_band_to_tridiagonal( &
            ld=int(ld,c_int), &
            n=int(n,c_int), &
            ne=int(ne,c_int), &
            ab=c_ab, &
            d=c_d, &
            e=c_e, &
            status=status, &
            want_q=1_c_int, &
            q=c_q, &
            lower=1_c_int)
        if(status/=0) error stop 2
        if(any(n_d/=c_d)) error stop 3
        if(any(n_e/=c_e)) error stop 3
        if(any(n_q/=c_q)) error stop 3
    end block
    block
        ! indefinite_complex_matrix.ldl_solve
        integer, parameter :: n=2
        integer, parameter :: nrhs=2
        integer(c_int) :: status
        complex(dp) :: n_b(n,nrhs)
        real(c_double) :: c_b(2,n,nrhs)
        complex(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(2,n,n)
        complex(dp) :: n_d(n,n)
        real(c_double) :: c_d(2,n,n)
        integer :: n_perm(n)
        integer(c_int) :: c_perm(n)
        complex(dp) :: n_x(n,nrhs)
        real(c_double) :: c_x(2,n,nrhs)
        n_b=reshape([ &
            cmplx(1.8999999999999999_dp,-0.90000000000000002_dp,dp), &
            cmplx(0.94999999999999996_dp,0.45000000000000001_dp,dp), &
            cmplx(3.7999999999999998_dp,-1.8_dp,dp), &
            cmplx(1.8999999999999999_dp,0.90000000000000002_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        n_lu=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp) &
            ],shape(n_lu))
        c_lu(1,:,:)=real(n_lu,dp)
        c_lu(2,:,:)=aimag(n_lu)
        n_d=reshape([ &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,-0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_d))
        c_d(1,:,:)=real(n_d,dp)
        c_d(2,:,:)=aimag(n_d)
        n_perm=reshape([ &
            1_c_int, &
            2_c_int &
            ],shape(n_perm))
        c_perm=n_perm
        call ldl_solve( &
            lu=n_lu, &
            d=n_d, &
            perm=n_perm, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true., &
            hermitian=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_complex_matrix_ldl_solve( &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            lu=c_lu, &
            d=c_d, &
            perm=c_perm, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int, &
            hermitian=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=cmplx(c_x(1,:,:),c_x(2,:,:),dp))) error stop 3
    end block
    block
        ! indefinite_complex_matrix.solve_indefinite
        integer, parameter :: n=2
        integer, parameter :: nrhs=2
        integer(c_int) :: status
        complex(dp) :: n_b(n,nrhs)
        real(c_double) :: c_b(2,n,nrhs)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,nrhs)
        real(c_double) :: c_x(2,n,nrhs)
        n_b=reshape([ &
            cmplx(1.8999999999999999_dp,-0.90000000000000002_dp,dp), &
            cmplx(0.94999999999999996_dp,0.45000000000000001_dp,dp), &
            cmplx(3.7999999999999998_dp,-1.8_dp,dp), &
            cmplx(1.8999999999999999_dp,0.90000000000000002_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        n_a=reshape([ &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,-0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call solve_indefinite( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true., &
            hermitian=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_complex_matrix_solve_indefinite( &
            n=int(n,c_int), &
            nrhs=int(nrhs,c_int), &
            a=c_a, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int, &
            hermitian=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=cmplx(c_x(1,:,:),c_x(2,:,:),dp))) error stop 3
    end block
    block
        ! indefinite_complex_vector.ldl_solve
        integer, parameter :: n=2
        integer(c_int) :: status
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(2,n,n)
        complex(dp) :: n_d(n,n)
        real(c_double) :: c_d(2,n,n)
        integer :: n_perm(n)
        integer(c_int) :: c_perm(n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        n_b=reshape([ &
            cmplx(1.8999999999999999_dp,-0.90000000000000002_dp,dp), &
            cmplx(0.94999999999999996_dp,0.45000000000000001_dp,dp) &
            ],shape(n_b))
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        n_lu=reshape([ &
            cmplx(1._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0._dp,dp) &
            ],shape(n_lu))
        c_lu(1,:,:)=real(n_lu,dp)
        c_lu(2,:,:)=aimag(n_lu)
        n_d=reshape([ &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,-0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_d))
        c_d(1,:,:)=real(n_d,dp)
        c_d(2,:,:)=aimag(n_d)
        n_perm=reshape([ &
            1_c_int, &
            2_c_int &
            ],shape(n_perm))
        c_perm=n_perm
        call ldl_solve( &
            lu=n_lu, &
            d=n_d, &
            perm=n_perm, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true., &
            hermitian=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_complex_vector_ldl_solve( &
            n=int(n,c_int), &
            lu=c_lu, &
            d=c_d, &
            perm=c_perm, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int, &
            hermitian=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=cmplx(c_x(1,:),c_x(2,:),dp))) error stop 3
    end block
    block
        ! indefinite_complex_vector.solve_indefinite
        integer, parameter :: n=2
        integer(c_int) :: status
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        n_b=reshape([ &
            cmplx(1.8999999999999999_dp,-0.90000000000000002_dp,dp), &
            cmplx(0.94999999999999996_dp,0.45000000000000001_dp,dp) &
            ],shape(n_b))
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        n_a=reshape([ &
            cmplx(0._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(1._dp,-0.20000000000000001_dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call solve_indefinite( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=status, &
            lower=.true., &
            hermitian=.true.)
        if(status/=0) error stop 1
        call scifort_indefinite_complex_vector_solve_indefinite( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            x=c_x, &
            status=status, &
            lower=1_c_int, &
            hermitian=1_c_int)
        if(status/=0) error stop 2
        if(any(n_x/=cmplx(c_x(1,:),c_x(2,:),dp))) error stop 3
    end block
    block
        ! band_reduce_complex.band_to_tridiagonal
        integer, parameter :: ld=2
        integer, parameter :: n=2
        integer, parameter :: ne=1
        integer(c_int) :: status
        complex(dp) :: n_ab(ld,n)
        real(c_double) :: c_ab(2,ld,n)
        real(dp) :: n_d(n)
        real(c_double) :: c_d(n)
        real(dp) :: n_e(ne)
        real(c_double) :: c_e(ne)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        n_ab=reshape([ &
            cmplx(2._dp,0._dp,dp), &
            cmplx(1._dp,0.20000000000000001_dp,dp), &
            cmplx(3._dp,0._dp,dp), &
            cmplx(0._dp,0._dp,dp) &
            ],shape(n_ab))
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        call band_to_tridiagonal( &
            ab=n_ab, &
            d=n_d, &
            e=n_e, &
            status=status, &
            q=n_q, &
            lower=.true.)
        if(status/=0) error stop 1
        call scifort_band_reduce_complex_band_to_tridiagonal( &
            ld=int(ld,c_int), &
            n=int(n,c_int), &
            ne=int(ne,c_int), &
            ab=c_ab, &
            d=c_d, &
            e=c_e, &
            status=status, &
            want_q=1_c_int, &
            q=c_q, &
            lower=1_c_int)
        if(status/=0) error stop 2
        if(any(n_d/=c_d)) error stop 3
        if(any(n_e/=c_e)) error stop 3
        if(any(n_q/=cmplx(c_q(1,:,:),c_q(2,:,:),dp))) error stop 3
    end block
    print *, "Native/C agreement: 34 structure/solve methods"
end program
