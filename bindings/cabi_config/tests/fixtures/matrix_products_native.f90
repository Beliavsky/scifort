! SPDX-License-Identifier: MIT
program product_native_agreement
    use iso_c_binding, only: c_double,c_int,c_int32_t,c_int64_t
    use iso_fortran_env, only: int32,int64
    use scifort_kinds, only: dp
    use scifort_linalg_khatri_rao, only: khatri_rao
    use scifort_c_api_generated_khatri_rao_i32_i32_22, only: &
        scifort_khatri_rao_i32_i32_22
    use scifort_c_api_generated_khatri_rao_i32_i32_33, only: &
        scifort_khatri_rao_i32_i32_33
    use scifort_c_api_generated_khatri_rao_i32_i32_23, only: &
        scifort_khatri_rao_i32_i32_23
    use scifort_c_api_generated_khatri_rao_i32_i32_32, only: &
        scifort_khatri_rao_i32_i32_32
    use scifort_c_api_generated_khatri_rao_i32_i64_22, only: &
        scifort_khatri_rao_i32_i64_22
    use scifort_c_api_generated_khatri_rao_i32_i64_33, only: &
        scifort_khatri_rao_i32_i64_33
    use scifort_c_api_generated_khatri_rao_i32_i64_23, only: &
        scifort_khatri_rao_i32_i64_23
    use scifort_c_api_generated_khatri_rao_i32_i64_32, only: &
        scifort_khatri_rao_i32_i64_32
    use scifort_c_api_generated_khatri_rao_i32_r_22, only: &
        scifort_khatri_rao_i32_r_22
    use scifort_c_api_generated_khatri_rao_i32_r_33, only: &
        scifort_khatri_rao_i32_r_33
    use scifort_c_api_generated_khatri_rao_i32_r_23, only: &
        scifort_khatri_rao_i32_r_23
    use scifort_c_api_generated_khatri_rao_i32_r_32, only: &
        scifort_khatri_rao_i32_r_32
    use scifort_c_api_generated_khatri_rao_i32_c_22, only: &
        scifort_khatri_rao_i32_c_22
    use scifort_c_api_generated_khatri_rao_i32_c_33, only: &
        scifort_khatri_rao_i32_c_33
    use scifort_c_api_generated_khatri_rao_i32_c_23, only: &
        scifort_khatri_rao_i32_c_23
    use scifort_c_api_generated_khatri_rao_i32_c_32, only: &
        scifort_khatri_rao_i32_c_32
    use scifort_c_api_generated_khatri_rao_i64_i32_22, only: &
        scifort_khatri_rao_i64_i32_22
    use scifort_c_api_generated_khatri_rao_i64_i32_33, only: &
        scifort_khatri_rao_i64_i32_33
    use scifort_c_api_generated_khatri_rao_i64_i32_23, only: &
        scifort_khatri_rao_i64_i32_23
    use scifort_c_api_generated_khatri_rao_i64_i32_32, only: &
        scifort_khatri_rao_i64_i32_32
    use scifort_c_api_generated_khatri_rao_i64_i64_22, only: &
        scifort_khatri_rao_i64_i64_22
    use scifort_c_api_generated_khatri_rao_i64_i64_33, only: &
        scifort_khatri_rao_i64_i64_33
    use scifort_c_api_generated_khatri_rao_i64_i64_23, only: &
        scifort_khatri_rao_i64_i64_23
    use scifort_c_api_generated_khatri_rao_i64_i64_32, only: &
        scifort_khatri_rao_i64_i64_32
    use scifort_c_api_generated_khatri_rao_i64_r_22, only: &
        scifort_khatri_rao_i64_r_22
    use scifort_c_api_generated_khatri_rao_i64_r_33, only: &
        scifort_khatri_rao_i64_r_33
    use scifort_c_api_generated_khatri_rao_i64_r_23, only: &
        scifort_khatri_rao_i64_r_23
    use scifort_c_api_generated_khatri_rao_i64_r_32, only: &
        scifort_khatri_rao_i64_r_32
    use scifort_c_api_generated_khatri_rao_i64_c_22, only: &
        scifort_khatri_rao_i64_c_22
    use scifort_c_api_generated_khatri_rao_i64_c_33, only: &
        scifort_khatri_rao_i64_c_33
    use scifort_c_api_generated_khatri_rao_i64_c_23, only: &
        scifort_khatri_rao_i64_c_23
    use scifort_c_api_generated_khatri_rao_i64_c_32, only: &
        scifort_khatri_rao_i64_c_32
    use scifort_c_api_generated_khatri_rao_r_i32_22, only: &
        scifort_khatri_rao_r_i32_22
    use scifort_c_api_generated_khatri_rao_r_i32_33, only: &
        scifort_khatri_rao_r_i32_33
    use scifort_c_api_generated_khatri_rao_r_i32_23, only: &
        scifort_khatri_rao_r_i32_23
    use scifort_c_api_generated_khatri_rao_r_i32_32, only: &
        scifort_khatri_rao_r_i32_32
    use scifort_c_api_generated_khatri_rao_r_i64_22, only: &
        scifort_khatri_rao_r_i64_22
    use scifort_c_api_generated_khatri_rao_r_i64_33, only: &
        scifort_khatri_rao_r_i64_33
    use scifort_c_api_generated_khatri_rao_r_i64_23, only: &
        scifort_khatri_rao_r_i64_23
    use scifort_c_api_generated_khatri_rao_r_i64_32, only: &
        scifort_khatri_rao_r_i64_32
    use scifort_c_api_generated_khatri_rao_r_r_22, only: &
        scifort_khatri_rao_r_r_22
    use scifort_c_api_generated_khatri_rao_r_r_33, only: &
        scifort_khatri_rao_r_r_33
    use scifort_c_api_generated_khatri_rao_r_r_23, only: &
        scifort_khatri_rao_r_r_23
    use scifort_c_api_generated_khatri_rao_r_r_32, only: &
        scifort_khatri_rao_r_r_32
    use scifort_c_api_generated_khatri_rao_r_c_22, only: &
        scifort_khatri_rao_r_c_22
    use scifort_c_api_generated_khatri_rao_r_c_33, only: &
        scifort_khatri_rao_r_c_33
    use scifort_c_api_generated_khatri_rao_r_c_23, only: &
        scifort_khatri_rao_r_c_23
    use scifort_c_api_generated_khatri_rao_r_c_32, only: &
        scifort_khatri_rao_r_c_32
    use scifort_c_api_generated_khatri_rao_c_i32_22, only: &
        scifort_khatri_rao_c_i32_22
    use scifort_c_api_generated_khatri_rao_c_i32_33, only: &
        scifort_khatri_rao_c_i32_33
    use scifort_c_api_generated_khatri_rao_c_i32_23, only: &
        scifort_khatri_rao_c_i32_23
    use scifort_c_api_generated_khatri_rao_c_i32_32, only: &
        scifort_khatri_rao_c_i32_32
    use scifort_c_api_generated_khatri_rao_c_i64_22, only: &
        scifort_khatri_rao_c_i64_22
    use scifort_c_api_generated_khatri_rao_c_i64_33, only: &
        scifort_khatri_rao_c_i64_33
    use scifort_c_api_generated_khatri_rao_c_i64_23, only: &
        scifort_khatri_rao_c_i64_23
    use scifort_c_api_generated_khatri_rao_c_i64_32, only: &
        scifort_khatri_rao_c_i64_32
    use scifort_c_api_generated_khatri_rao_c_r_22, only: &
        scifort_khatri_rao_c_r_22
    use scifort_c_api_generated_khatri_rao_c_r_33, only: &
        scifort_khatri_rao_c_r_33
    use scifort_c_api_generated_khatri_rao_c_r_23, only: &
        scifort_khatri_rao_c_r_23
    use scifort_c_api_generated_khatri_rao_c_r_32, only: &
        scifort_khatri_rao_c_r_32
    use scifort_c_api_generated_khatri_rao_c_c_22, only: &
        scifort_khatri_rao_c_c_22
    use scifort_c_api_generated_khatri_rao_c_c_33, only: &
        scifort_khatri_rao_c_c_33
    use scifort_c_api_generated_khatri_rao_c_c_23, only: &
        scifort_khatri_rao_c_c_23
    use scifort_c_api_generated_khatri_rao_c_c_32, only: &
        scifort_khatri_rao_c_c_32
    use iso_c_binding, only: c_ptr,c_associated
    use scifort_linalg_block_diag, only: as_block,block_diag
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_create_i32
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_create_i64
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_create_f64
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_create_c128
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_release
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_shape
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_i32_r2
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_i32_r3
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_i64_r2
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_i64_r3
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_real_r2
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_real_r3
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_complex_r2
    use scifort_c_api_generated_block_diagonal, only: &
        scifort_block_diag_complex_r3
    implicit none
    block
        ! khatri_rao_i32_i32_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        integer(int32) :: n_c(p,k)
        integer(c_int32_t) :: c_c(p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i32_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_i32_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        integer(int32) :: n_c(batch,p,k)
        integer(c_int32_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i32_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_i32_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        integer(int32) :: n_c(batch,p,k)
        integer(c_int32_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32, &
            13_int32, &
            14_int32, &
            15_int32, &
            16_int32, &
            17_int32, &
            18_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i32_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_i32_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        integer(int32) :: n_c(batch,p,k)
        integer(c_int32_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i32_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_i64_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        integer(int64) :: n_c(p,k)
        integer(c_int64_t) :: c_c(p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i64_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_i64_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i64_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_i64_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64, &
            13_int64, &
            14_int64, &
            15_int64, &
            16_int64, &
            17_int64, &
            18_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i64_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_i64_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_i64_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_r_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        real(dp) :: n_c(p,k)
        real(c_double) :: c_c(p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_r_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_r_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_r_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_r_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp, &
            13._dp, &
            14._dp, &
            15._dp, &
            16._dp, &
            17._dp, &
            18._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_r_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_r_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_r_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i32_c_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(p,k)
        real(c_double) :: c_c(2,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_c_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:),c_c(2,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_i32_c_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_c_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_i32_c_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(n,k)
        integer(c_int32_t) :: c_a(n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp), &
            cmplx(10._dp,-1.25_dp,dp), &
            cmplx(11._dp,-1.375_dp,dp), &
            cmplx(12._dp,-1.5_dp,dp), &
            cmplx(13._dp,-1.625_dp,dp), &
            cmplx(14._dp,-1.75_dp,dp), &
            cmplx(15._dp,-1.875_dp,dp), &
            cmplx(16._dp,-2._dp,dp), &
            cmplx(17._dp,-2.125_dp,dp), &
            cmplx(18._dp,-2.25_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_c_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_i32_c_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int32) :: n_a(ba,n,k)
        integer(c_int32_t) :: c_a(ba,n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i32_c_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_i64_i32_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        integer(int64) :: n_c(p,k)
        integer(c_int64_t) :: c_c(p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i32_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_i32_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i32_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_i32_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32, &
            13_int32, &
            14_int32, &
            15_int32, &
            16_int32, &
            17_int32, &
            18_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i32_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_i32_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i32_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_i64_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        integer(int64) :: n_c(p,k)
        integer(c_int64_t) :: c_c(p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i64_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_i64_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i64_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_i64_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64, &
            13_int64, &
            14_int64, &
            15_int64, &
            16_int64, &
            17_int64, &
            18_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i64_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_i64_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        integer(int64) :: n_c(batch,p,k)
        integer(c_int64_t) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_i64_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_r_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        real(dp) :: n_c(p,k)
        real(c_double) :: c_c(p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_r_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_r_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_r_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_r_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp, &
            13._dp, &
            14._dp, &
            15._dp, &
            16._dp, &
            17._dp, &
            18._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_r_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_r_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_r_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_i64_c_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(p,k)
        real(c_double) :: c_c(2,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_c_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:),c_c(2,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_i64_c_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_c_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_i64_c_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(n,k)
        integer(c_int64_t) :: c_a(n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp), &
            cmplx(10._dp,-1.25_dp,dp), &
            cmplx(11._dp,-1.375_dp,dp), &
            cmplx(12._dp,-1.5_dp,dp), &
            cmplx(13._dp,-1.625_dp,dp), &
            cmplx(14._dp,-1.75_dp,dp), &
            cmplx(15._dp,-1.875_dp,dp), &
            cmplx(16._dp,-2._dp,dp), &
            cmplx(17._dp,-2.125_dp,dp), &
            cmplx(18._dp,-2.25_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_c_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_i64_c_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        integer(int64) :: n_a(ba,n,k)
        integer(c_int64_t) :: c_a(ba,n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64 &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_i64_c_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_r_i32_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        real(dp) :: n_c(p,k)
        real(c_double) :: c_c(p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i32_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_i32_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i32_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_i32_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32, &
            13_int32, &
            14_int32, &
            15_int32, &
            16_int32, &
            17_int32, &
            18_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i32_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_i32_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i32_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_i64_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        real(dp) :: n_c(p,k)
        real(c_double) :: c_c(p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i64_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_i64_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i64_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_i64_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64, &
            13_int64, &
            14_int64, &
            15_int64, &
            16_int64, &
            17_int64, &
            18_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i64_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_i64_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_i64_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_r_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        real(dp) :: n_c(p,k)
        real(c_double) :: c_c(p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_r_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_r_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_r_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_r_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp, &
            13._dp, &
            14._dp, &
            15._dp, &
            16._dp, &
            17._dp, &
            18._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_r_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_r_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        real(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_r_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=c_c)) error stop 3
    end block
    block
        ! khatri_rao_r_c_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(p,k)
        real(c_double) :: c_c(2,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_c_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:),c_c(2,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_r_c_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_c_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_r_c_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(n,k)
        real(c_double) :: c_a(n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp), &
            cmplx(10._dp,-1.25_dp,dp), &
            cmplx(11._dp,-1.375_dp,dp), &
            cmplx(12._dp,-1.5_dp,dp), &
            cmplx(13._dp,-1.625_dp,dp), &
            cmplx(14._dp,-1.75_dp,dp), &
            cmplx(15._dp,-1.875_dp,dp), &
            cmplx(16._dp,-2._dp,dp), &
            cmplx(17._dp,-2.125_dp,dp), &
            cmplx(18._dp,-2.25_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_c_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_r_c_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        real(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(ba,n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp &
            ],shape(n_a))
        c_a=n_a
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_r_c_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i32_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        complex(dp) :: n_c(p,k)
        real(c_double) :: c_c(2,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i32_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:),c_c(2,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i32_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i32_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i32_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        integer(int32) :: n_b(bb,m,k)
        integer(c_int32_t) :: c_b(bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32, &
            10_int32, &
            11_int32, &
            12_int32, &
            13_int32, &
            14_int32, &
            15_int32, &
            16_int32, &
            17_int32, &
            18_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i32_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i32_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        integer(int32) :: n_b(m,k)
        integer(c_int32_t) :: c_b(m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32, &
            9_int32 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i32_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i64_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        complex(dp) :: n_c(p,k)
        real(c_double) :: c_c(2,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i64_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:),c_c(2,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i64_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i64_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i64_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        integer(int64) :: n_b(bb,m,k)
        integer(c_int64_t) :: c_b(bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64, &
            10_int64, &
            11_int64, &
            12_int64, &
            13_int64, &
            14_int64, &
            15_int64, &
            16_int64, &
            17_int64, &
            18_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i64_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_i64_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        integer(int64) :: n_b(m,k)
        integer(c_int64_t) :: c_b(m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            1_int64, &
            2_int64, &
            3_int64, &
            4_int64, &
            5_int64, &
            6_int64, &
            7_int64, &
            8_int64, &
            9_int64 &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_i64_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_r_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        complex(dp) :: n_c(p,k)
        real(c_double) :: c_c(2,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_r_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:),c_c(2,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_r_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_r_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_r_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        real(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp, &
            10._dp, &
            11._dp, &
            12._dp, &
            13._dp, &
            14._dp, &
            15._dp, &
            16._dp, &
            17._dp, &
            18._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_r_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_r_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        real(dp) :: n_b(m,k)
        real(c_double) :: c_b(m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            1._dp, &
            2._dp, &
            3._dp, &
            4._dp, &
            5._dp, &
            6._dp, &
            7._dp, &
            8._dp, &
            9._dp &
            ],shape(n_b))
        c_b=n_b
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_r_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_c_22
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(p,k)
        real(c_double) :: c_c(2,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_c_22( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:),c_c(2,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_c_33
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=1
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_c_33( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_c_23
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: bb=2
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(n,k)
        real(c_double) :: c_a(2,n,k)
        complex(dp) :: n_b(bb,m,k)
        real(c_double) :: c_b(2,bb,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp) &
            ],shape(n_a))
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp), &
            cmplx(10._dp,-1.25_dp,dp), &
            cmplx(11._dp,-1.375_dp,dp), &
            cmplx(12._dp,-1.5_dp,dp), &
            cmplx(13._dp,-1.625_dp,dp), &
            cmplx(14._dp,-1.75_dp,dp), &
            cmplx(15._dp,-1.875_dp,dp), &
            cmplx(16._dp,-2._dp,dp), &
            cmplx(17._dp,-2.125_dp,dp), &
            cmplx(18._dp,-2.25_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:,:)=real(n_b,dp)
        c_b(2,:,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_c_23( &
            n=int(n,c_int), &
            k=int(k,c_int), &
            bb=int(bb,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! khatri_rao_c_c_32
        integer, parameter :: ba=2
        integer, parameter :: n=2
        integer, parameter :: k=3
        integer, parameter :: m=3
        integer, parameter :: batch=2
        integer, parameter :: p=6
        integer(c_int) :: status
        complex(dp) :: n_a(ba,n,k)
        real(c_double) :: c_a(2,ba,n,k)
        complex(dp) :: n_b(m,k)
        real(c_double) :: c_b(2,m,k)
        complex(dp) :: n_c(batch,p,k)
        real(c_double) :: c_c(2,batch,p,k)
        n_a=reshape([ &
            cmplx(1._dp,0.25_dp,dp), &
            cmplx(2._dp,0.5_dp,dp), &
            cmplx(3._dp,0.75_dp,dp), &
            cmplx(4._dp,1._dp,dp), &
            cmplx(5._dp,1.25_dp,dp), &
            cmplx(6._dp,1.5_dp,dp), &
            cmplx(7._dp,1.75_dp,dp), &
            cmplx(8._dp,2._dp,dp), &
            cmplx(9._dp,2.25_dp,dp), &
            cmplx(10._dp,2.5_dp,dp), &
            cmplx(11._dp,2.75_dp,dp), &
            cmplx(12._dp,3._dp,dp) &
            ],shape(n_a))
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        n_b=reshape([ &
            cmplx(1._dp,-0.125_dp,dp), &
            cmplx(2._dp,-0.25_dp,dp), &
            cmplx(3._dp,-0.375_dp,dp), &
            cmplx(4._dp,-0.5_dp,dp), &
            cmplx(5._dp,-0.625_dp,dp), &
            cmplx(6._dp,-0.75_dp,dp), &
            cmplx(7._dp,-0.875_dp,dp), &
            cmplx(8._dp,-1._dp,dp), &
            cmplx(9._dp,-1.125_dp,dp) &
            ],shape(n_b))
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call khatri_rao(n_a,n_b,n_c,status)
        if(status/=0) error stop 1
        call scifort_khatri_rao_c_c_32( &
            ba=int(ba,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            m=int(m,c_int), &
            batch=int(batch,c_int), &
            p=int(p,c_int), &
            a=c_a, &
            b=c_b, &
            c=c_c, &
            status=status)
        if(status/=0) error stop 2
        if(any(n_c/=cmplx(c_c(1,:,:,:),c_c(2,:,:,:),dp))) error stop 3
    end block
    block
        ! Native block constructor i32, input rank 0.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int32) :: values(1),expected(1,1)
        integer(c_int32_t) :: cv(1)
        integer(c_int32_t) :: actual(1,1)
        values=[ &
            1_int32 &
            ]
        cv=values
        call scifort_block_create_i32( &
            count=1_c_int,values=cv,input_rank=0_c_int, &
            batches=1_c_int,rows=1_c_int,cols=1_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=1_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=1 .or. b/=1) error stop 6
        call block_diag([as_block(values(1))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i32_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor i32, input rank 1.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int32) :: values(2),expected(1,2)
        integer(c_int32_t) :: cv(2)
        integer(c_int32_t) :: actual(1,2)
        values=[ &
            1_int32, &
            2_int32 &
            ]
        cv=values
        call scifort_block_create_i32( &
            count=2_c_int,values=cv,input_rank=1_c_int, &
            batches=1_c_int,rows=1_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=1_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(values)],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i32_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor i32, input rank 2.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int32) :: values(4),expected(2,2)
        integer(c_int32_t) :: cv(4)
        integer(c_int32_t) :: actual(2,2)
        values=[ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32 &
            ]
        cv=values
        call scifort_block_create_i32( &
            count=4_c_int,values=cv,input_rank=2_c_int, &
            batches=1_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=1_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(reshape(values,[2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i32_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor i32, input rank 3.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int32) :: values(8),expected(2,2,2)
        integer(c_int32_t) :: cv(8)
        integer(c_int32_t) :: actual(2,2,2)
        values=[ &
            1_int32, &
            2_int32, &
            3_int32, &
            4_int32, &
            5_int32, &
            6_int32, &
            7_int32, &
            8_int32 &
            ]
        cv=values
        call scifort_block_create_i32( &
            count=8_c_int,values=cv,input_rank=3_c_int, &
            batches=2_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=1_c_int,output_rank=3_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=2) error stop 6
        call block_diag([as_block(reshape(values,[2,2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i32_r3( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,batch=b,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor i64, input rank 0.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int64) :: values(1),expected(1,1)
        integer(c_int64_t) :: cv(1)
        integer(c_int64_t) :: actual(1,1)
        values=[ &
            9007199254740993_int64 &
            ]
        cv=values
        call scifort_block_create_i64( &
            count=1_c_int,values=cv,input_rank=0_c_int, &
            batches=1_c_int,rows=1_c_int,cols=1_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=2_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=1 .or. b/=1) error stop 6
        call block_diag([as_block(values(1))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i64_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor i64, input rank 1.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int64) :: values(2),expected(1,2)
        integer(c_int64_t) :: cv(2)
        integer(c_int64_t) :: actual(1,2)
        values=[ &
            9007199254740993_int64, &
            9007199254740994_int64 &
            ]
        cv=values
        call scifort_block_create_i64( &
            count=2_c_int,values=cv,input_rank=1_c_int, &
            batches=1_c_int,rows=1_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=2_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(values)],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i64_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor i64, input rank 2.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int64) :: values(4),expected(2,2)
        integer(c_int64_t) :: cv(4)
        integer(c_int64_t) :: actual(2,2)
        values=[ &
            9007199254740993_int64, &
            9007199254740994_int64, &
            9007199254740995_int64, &
            9007199254740996_int64 &
            ]
        cv=values
        call scifort_block_create_i64( &
            count=4_c_int,values=cv,input_rank=2_c_int, &
            batches=1_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=2_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(reshape(values,[2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i64_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor i64, input rank 3.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        integer(int64) :: values(8),expected(2,2,2)
        integer(c_int64_t) :: cv(8)
        integer(c_int64_t) :: actual(2,2,2)
        values=[ &
            9007199254740993_int64, &
            9007199254740994_int64, &
            9007199254740995_int64, &
            9007199254740996_int64, &
            9007199254740997_int64, &
            9007199254740998_int64, &
            9007199254740999_int64, &
            9007199254741000_int64 &
            ]
        cv=values
        call scifort_block_create_i64( &
            count=8_c_int,values=cv,input_rank=3_c_int, &
            batches=2_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=2_c_int,output_rank=3_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=2) error stop 6
        call block_diag([as_block(reshape(values,[2,2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_i64_r3( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,batch=b,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor real, input rank 0.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        real(dp) :: values(1),expected(1,1)
        real(c_double) :: cv(1)
        real(c_double) :: actual(1,1)
        values=[ &
            1.0_dp &
            ]
        cv=values
        call scifort_block_create_f64( &
            count=1_c_int,values=cv,input_rank=0_c_int, &
            batches=1_c_int,rows=1_c_int,cols=1_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=3_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=1 .or. b/=1) error stop 6
        call block_diag([as_block(values(1))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_real_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor real, input rank 1.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        real(dp) :: values(2),expected(1,2)
        real(c_double) :: cv(2)
        real(c_double) :: actual(1,2)
        values=[ &
            1.0_dp, &
            2.0_dp &
            ]
        cv=values
        call scifort_block_create_f64( &
            count=2_c_int,values=cv,input_rank=1_c_int, &
            batches=1_c_int,rows=1_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=3_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(values)],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_real_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor real, input rank 2.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        real(dp) :: values(4),expected(2,2)
        real(c_double) :: cv(4)
        real(c_double) :: actual(2,2)
        values=[ &
            1.0_dp, &
            2.0_dp, &
            3.0_dp, &
            4.0_dp &
            ]
        cv=values
        call scifort_block_create_f64( &
            count=4_c_int,values=cv,input_rank=2_c_int, &
            batches=1_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=3_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(reshape(values,[2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_real_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor real, input rank 3.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        real(dp) :: values(8),expected(2,2,2)
        real(c_double) :: cv(8)
        real(c_double) :: actual(2,2,2)
        values=[ &
            1.0_dp, &
            2.0_dp, &
            3.0_dp, &
            4.0_dp, &
            5.0_dp, &
            6.0_dp, &
            7.0_dp, &
            8.0_dp &
            ]
        cv=values
        call scifort_block_create_f64( &
            count=8_c_int,values=cv,input_rank=3_c_int, &
            batches=2_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=3_c_int,output_rank=3_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=2) error stop 6
        call block_diag([as_block(reshape(values,[2,2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_real_r3( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,batch=b,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=actual)) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor complex, input rank 0.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        complex(dp) :: values(1),expected(1,1)
        real(c_double) :: cv(2,1)
        real(c_double) :: actual(2,1,1)
        values=[ &
            cmplx(1.0_dp,1.0_dp/4,dp) &
            ]
        cv(1,:)=real(values,dp)
        cv(2,:)=aimag(values)
        call scifort_block_create_c128( &
            count=1_c_int,values=cv,input_rank=0_c_int, &
            batches=1_c_int,rows=1_c_int,cols=1_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=4_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=1 .or. b/=1) error stop 6
        call block_diag([as_block(values(1))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_complex_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=cmplx(actual(1,:,:),actual(2,:,:),dp))) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor complex, input rank 1.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        complex(dp) :: values(2),expected(1,2)
        real(c_double) :: cv(2,2)
        real(c_double) :: actual(2,1,2)
        values=[ &
            cmplx(1.0_dp,1.0_dp/4,dp), &
            cmplx(2.0_dp,2.0_dp/4,dp) &
            ]
        cv(1,:)=real(values,dp)
        cv(2,:)=aimag(values)
        call scifort_block_create_c128( &
            count=2_c_int,values=cv,input_rank=1_c_int, &
            batches=1_c_int,rows=1_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=4_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=1 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(values)],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_complex_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=cmplx(actual(1,:,:),actual(2,:,:),dp))) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor complex, input rank 2.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        complex(dp) :: values(4),expected(2,2)
        real(c_double) :: cv(2,4)
        real(c_double) :: actual(2,2,2)
        values=[ &
            cmplx(1.0_dp,1.0_dp/4,dp), &
            cmplx(2.0_dp,2.0_dp/4,dp), &
            cmplx(3.0_dp,3.0_dp/4,dp), &
            cmplx(4.0_dp,4.0_dp/4,dp) &
            ]
        cv(1,:)=real(values,dp)
        cv(2,:)=aimag(values)
        call scifort_block_create_c128( &
            count=4_c_int,values=cv,input_rank=2_c_int, &
            batches=1_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=4_c_int,output_rank=2_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=1) error stop 6
        call block_diag([as_block(reshape(values,[2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_complex_r2( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=cmplx(actual(1,:,:),actual(2,:,:),dp))) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    block
        ! Native block constructor complex, input rank 3.
        type(c_ptr) :: handle,handles(1)
        integer(c_int) :: status,r,c,b
        complex(dp) :: values(8),expected(2,2,2)
        real(c_double) :: cv(2,8)
        real(c_double) :: actual(2,2,2,2)
        values=[ &
            cmplx(1.0_dp,1.0_dp/4,dp), &
            cmplx(2.0_dp,2.0_dp/4,dp), &
            cmplx(3.0_dp,3.0_dp/4,dp), &
            cmplx(4.0_dp,4.0_dp/4,dp), &
            cmplx(5.0_dp,5.0_dp/4,dp), &
            cmplx(6.0_dp,6.0_dp/4,dp), &
            cmplx(7.0_dp,7.0_dp/4,dp), &
            cmplx(8.0_dp,8.0_dp/4,dp) &
            ]
        cv(1,:)=real(values,dp)
        cv(2,:)=aimag(values)
        call scifort_block_create_c128( &
            count=8_c_int,values=cv,input_rank=3_c_int, &
            batches=2_c_int,rows=2_c_int,cols=2_c_int,handle=handle,status=status)
        if(status/=0 .or. .not. c_associated(handle)) error stop 5
        handles(1)=handle
        call scifort_block_shape( &
            nblocks=1_c_int,handles=handles,output_kind=4_c_int,output_rank=3_c_int, &
            rows=r,cols=c,batches=b,status=status)
        if(status/=0 .or. r/=2 .or. c/=2 .or. b/=2) error stop 6
        call block_diag([as_block(reshape(values,[2,2,2]))],expected,status)
        if(status/=0) error stop 7
        call scifort_block_diag_complex_r3( &
            nblocks=1_c_int,handles=handles,rows=r,cols=c,batch=b,a=actual,status=status)
        if(status/=0) error stop 8
        if(any(expected/=cmplx(actual(1,:,:,:),actual(2,:,:,:),dp))) error stop 9
        call scifort_block_release(handle,status)
        if(status/=0 .or. c_associated(handle)) error stop 10
    end block
    print *, 'Native/C agreement: 78 product/block methods'
end program
