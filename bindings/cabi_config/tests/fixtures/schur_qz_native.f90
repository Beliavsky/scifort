! SPDX-License-Identifier: MIT
program schur_qz_native_comparison
    use iso_c_binding, only: c_int,c_double,c_null_funptr,c_null_ptr
    use scifort_kinds, only: dp
    use scifort_linalg_schur, only: schur,rsf2csf
    use scifort_linalg_qz, only: qz
    use scifort_linalg_ordqz, only: ordqz,ordqz_factors
    use scifort_linalg_real_qz, only: real_qz,real_qz_eigenvalues,real_qz_check
    use scifort_c_api_generated_schur_real
    use scifort_c_api_generated_schur_real_complex
    use scifort_c_api_generated_schur_complex
    use scifort_c_api_generated_qz_rr
    use scifort_c_api_generated_qz_rc
    use scifort_c_api_generated_qz_cr
    use scifort_c_api_generated_qz_cc
    use scifort_c_api_generated_ordqz_rr
    use scifort_c_api_generated_ordqz_rc
    use scifort_c_api_generated_ordqz_cr
    use scifort_c_api_generated_ordqz_cc
    use scifort_c_api_generated_qz_real
    use scifort_c_api_generated_ordqz_real
    use scifort_c_api_generated_schur_factors_real
    use scifort_c_api_generated_schur_factors_complex
    implicit none
    block
        ! schur_real.rsf2csf.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_tr(n,n)
        real(dp) :: n_zr(n,n)
        complex(dp) :: n_tc(n,n)
        real(c_double) :: c_tc(2,n,n)
        complex(dp) :: n_zc(n,n)
        real(c_double) :: c_zc(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_tr=0
        do i=1,n
            n_tr(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_zr=0
        do i=1,n
            n_zr(i,i)=1._dp
        end do
        c_tc=-71
        c_zc=-71
        c_status=-71
        call rsf2csf( &
            tr=n_tr, &
            zr=n_zr, &
            tc=n_tc, &
            zc=n_zc, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_schur_real_rsf2csf_f64( &
            n=int(n,c_int), &
            tr=n_tr, &
            zr=n_zr, &
            tc=c_tc, &
            zc=c_zc, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_tc(1,:,:),c_tc(2,:,:),kind=dp)/=n_tc)) error stop 4
        if (any(cmplx(c_zc(1,:,:),c_zc(2,:,:),kind=dp)/=n_zc)) error stop 4
    end block
    block
        ! schur_real.schur.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_t(n,n)
        real(c_double) :: c_t(n,n)
        real(dp) :: n_z(n,n)
        real(c_double) :: c_z(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        c_t=-71
        c_z=-71
        c_status=-71
        n_sort='none'
        c_sdim=-71
        call schur( &
            a=n_a, &
            t=n_t, &
            z=n_z, &
            status=n_status, &
            sort=n_sort, &
            sdim=n_sdim)
        if (n_status/=0) error stop 2
        call scifort_schur_real_schur_f64( &
            n=int(n,c_int), &
            a=n_a, &
            t=c_t, &
            z=c_z, &
            status=c_status, &
            sort=0_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr)
        if (c_status/=0) error stop 3
        if (any(c_t/=n_t)) error stop 4
        if (any(c_z/=n_z)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! schur_real_complex.schur.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        complex(dp) :: n_t(n,n)
        real(c_double) :: c_t(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        c_t=-71
        c_z=-71
        c_status=-71
        n_sort='none'
        c_sdim=-71
        call schur( &
            a=n_a, &
            t=n_t, &
            z=n_z, &
            status=n_status, &
            sort=n_sort, &
            sdim=n_sdim)
        if (n_status/=0) error stop 2
        call scifort_schur_real_complex_schur_f64( &
            n=int(n,c_int), &
            a=n_a, &
            t=c_t, &
            z=c_z, &
            status=c_status, &
            sort=0_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_t(1,:,:),c_t(2,:,:),kind=dp)/=n_t)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! schur_complex.schur.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_t(n,n)
        real(c_double) :: c_t(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        c_t=-71
        c_z=-71
        c_status=-71
        n_sort='none'
        c_sdim=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call schur( &
            a=n_a, &
            t=n_t, &
            z=n_z, &
            status=n_status, &
            sort=n_sort, &
            sdim=n_sdim)
        if (n_status/=0) error stop 2
        call scifort_schur_complex_schur_f64( &
            n=int(n,c_int), &
            a=c_a, &
            t=c_t, &
            z=c_z, &
            status=c_status, &
            sort=0_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_t(1,:,:),c_t(2,:,:),kind=dp)/=n_t)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! qz_rr.qz.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_method='auto'
        call qz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_qz_rr_qz_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
    end block
    block
        ! qz_rc.qz.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_method='auto'
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call qz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_qz_rc_qz_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
    end block
    block
        ! qz_cr.qz.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_method='auto'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call qz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_qz_cr_qz_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=n_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
    end block
    block
        ! qz_cc.qz.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_method='auto'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call qz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_qz_cc_qz_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
    end block
    block
        ! ordqz_rr.ordqz.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_sort='lhp'
        c_sdim=-71
        n_method='auto'
        call ordqz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            sort=n_sort, &
            sdim=n_sdim, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_ordqz_rr_ordqz_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            sort=1_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! ordqz_rc.ordqz.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_sort='lhp'
        c_sdim=-71
        n_method='auto'
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call ordqz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            sort=n_sort, &
            sdim=n_sdim, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_ordqz_rc_ordqz_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            sort=1_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! ordqz_cr.ordqz.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_sort='lhp'
        c_sdim=-71
        n_method='auto'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call ordqz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            sort=n_sort, &
            sdim=n_sdim, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_ordqz_cr_ordqz_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=n_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            sort=1_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! ordqz_cc.ordqz.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_sort='lhp'
        c_sdim=-71
        n_method='auto'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call ordqz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            sort=n_sort, &
            sdim=n_sdim, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_ordqz_cc_ordqz_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            sort=1_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! qz_real.real_qz.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        real(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(n,n)
        real(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(n,n)
        real(dp) :: n_q(n,n)
        real(c_double) :: c_q(n,n)
        real(dp) :: n_z(n,n)
        real(c_double) :: c_z(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        real(dp) :: n_beta(n)
        real(c_double) :: c_beta(n)
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_method='auto'
        call real_qz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_qz_real_real_qz_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_aa/=n_aa)) error stop 4
        if (any(c_bb/=n_bb)) error stop 4
        if (any(c_q/=n_q)) error stop 4
        if (any(c_z/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(c_beta/=n_beta)) error stop 4
    end block
    block
        ! qz_real.real_qz_check.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        real(dp) :: n_aa(n,n)
        real(dp) :: n_bb(n,n)
        real(dp) :: n_q(n,n)
        real(dp) :: n_z(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_aa=0
        do i=1,n
            n_aa(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_bb=0
        do i=1,n
            n_bb(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_z=0
        do i=1,n
            n_z(i,i)=1._dp
        end do
        c_status=-71
        call real_qz_check( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_qz_real_real_qz_check_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=c_status)
        if (c_status/=0) error stop 3
    end block
    block
        ! qz_real.real_qz_eigenvalues.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_aa(n,n)
        real(dp) :: n_bb(n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        real(dp) :: n_beta(n)
        real(c_double) :: c_beta(n)
        integer :: n_status
        integer(c_int) :: c_status
        n_aa=0
        do i=1,n
            n_aa(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_bb=0
        do i=1,n
            n_bb(i,i)=1._dp
        end do
        c_alpha=-71
        c_beta=-71
        c_status=-71
        call real_qz_eigenvalues( &
            aa=n_aa, &
            bb=n_bb, &
            alpha=n_alpha, &
            beta=n_beta, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_qz_real_real_qz_eigenvalues_f64( &
            n=int(n,c_int), &
            aa=n_aa, &
            bb=n_bb, &
            alpha=c_alpha, &
            beta=c_beta, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(c_beta/=n_beta)) error stop 4
    end block
    block
        ! ordqz_real.ordqz.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        real(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(n,n)
        real(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(n,n)
        real(dp) :: n_q(n,n)
        real(c_double) :: c_q(n,n)
        real(dp) :: n_z(n,n)
        real(c_double) :: c_z(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        real(dp) :: n_beta(n)
        real(c_double) :: c_beta(n)
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        c_alpha=-71
        c_beta=-71
        n_sort='lhp'
        c_sdim=-71
        n_method='auto'
        call ordqz( &
            a=n_a, &
            b=n_b, &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            sort=n_sort, &
            sdim=n_sdim, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_ordqz_real_ordqz_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            alpha=c_alpha, &
            beta=c_beta, &
            sort=1_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_aa/=n_aa)) error stop 4
        if (any(c_bb/=n_bb)) error stop 4
        if (any(c_q/=n_q)) error stop 4
        if (any(c_z/=n_z)) error stop 4
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) error stop 4
        if (any(c_beta/=n_beta)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! schur_factors_real.reorder_real.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a_in(n,n)
        real(dp) :: n_b_in(n,n)
        real(dp) :: n_q_in(n,n)
        real(dp) :: n_z_in(n,n)
        real(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(n,n)
        real(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(n,n)
        real(dp) :: n_q(n,n)
        real(c_double) :: c_q(n,n)
        real(dp) :: n_z(n,n)
        real(c_double) :: c_z(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        n_a_in=0
        do i=1,n
            n_a_in(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b_in=0
        do i=1,n
            n_b_in(i,i)=1._dp
        end do
        n_q_in=0
        do i=1,n
            n_q_in(i,i)=1._dp
        end do
        n_z_in=0
        do i=1,n
            n_z_in(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        n_sort='lhp'
        c_sdim=-71
        n_aa=n_a_in
        n_bb=n_b_in
        n_q=n_q_in
        n_z=n_z_in
        call ordqz_factors( &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            sort=n_sort, &
            sdim=n_sdim)
        if (n_status/=0) error stop 2
        call scifort_schur_factors_real_reorder_real_f64( &
            n=int(n,c_int), &
            a_in=n_a_in, &
            b_in=n_b_in, &
            q_in=n_q_in, &
            z_in=n_z_in, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            sort=1_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr)
        if (c_status/=0) error stop 3
        if (any(c_aa/=n_aa)) error stop 4
        if (any(c_bb/=n_bb)) error stop 4
        if (any(c_q/=n_q)) error stop 4
        if (any(c_z/=n_z)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    block
        ! schur_factors_complex.reorder_complex.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a_in(n,n)
        real(c_double) :: c_a_in(2,n,n)
        complex(dp) :: n_b_in(n,n)
        real(c_double) :: c_b_in(2,n,n)
        complex(dp) :: n_q_in(n,n)
        real(c_double) :: c_q_in(2,n,n)
        complex(dp) :: n_z_in(n,n)
        real(c_double) :: c_z_in(2,n,n)
        complex(dp) :: n_aa(n,n)
        real(c_double) :: c_aa(2,n,n)
        complex(dp) :: n_bb(n,n)
        real(c_double) :: c_bb(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_sort
        integer :: n_sdim
        integer(c_int) :: c_sdim
        n_a_in=0
        do i=1,n
            n_a_in(i,i)=merge(-real(i,dp),real(i,dp),mod(i,2)==1)
        end do
        n_b_in=0
        do i=1,n
            n_b_in(i,i)=1._dp
        end do
        n_q_in=0
        do i=1,n
            n_q_in(i,i)=1._dp
        end do
        n_z_in=0
        do i=1,n
            n_z_in(i,i)=1._dp
        end do
        c_aa=-71
        c_bb=-71
        c_q=-71
        c_z=-71
        c_status=-71
        n_sort='lhp'
        c_sdim=-71
        c_a_in(1,:,:)=real(n_a_in,dp)
        c_a_in(2,:,:)=aimag(n_a_in)
        c_b_in(1,:,:)=real(n_b_in,dp)
        c_b_in(2,:,:)=aimag(n_b_in)
        c_q_in(1,:,:)=real(n_q_in,dp)
        c_q_in(2,:,:)=aimag(n_q_in)
        c_z_in(1,:,:)=real(n_z_in,dp)
        c_z_in(2,:,:)=aimag(n_z_in)
        n_aa=n_a_in
        n_bb=n_b_in
        n_q=n_q_in
        n_z=n_z_in
        call ordqz_factors( &
            aa=n_aa, &
            bb=n_bb, &
            q=n_q, &
            z=n_z, &
            status=n_status, &
            sort=n_sort, &
            sdim=n_sdim)
        if (n_status/=0) error stop 2
        call scifort_schur_factors_complex_reorder_complex_f64( &
            n=int(n,c_int), &
            a_in=c_a_in, &
            b_in=c_b_in, &
            q_in=c_q_in, &
            z_in=c_z_in, &
            aa=c_aa, &
            bb=c_bb, &
            q=c_q, &
            z=c_z, &
            status=c_status, &
            sort=1_c_int, &
            sdim=c_sdim, &
            selector=c_null_funptr, &
            selector_context=c_null_ptr)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_aa(1,:,:),c_aa(2,:,:),kind=dp)/=n_aa)) error stop 4
        if (any(cmplx(c_bb(1,:,:),c_bb(2,:,:),kind=dp)/=n_bb)) error stop 4
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (c_sdim/=n_sdim) error stop 4
    end block
    print *, 'Schur/QZ native/C agreement passed for 18 methods'
end program
