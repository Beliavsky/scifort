! SPDX-License-Identifier: MIT
program analytic_linalg_native_comparison
    use iso_c_binding, only: c_int,c_double,c_funloc,c_null_funptr,c_null_ptr,c_ptr
    use scifort_kinds, only: dp
    use scifort_linalg_balance, only: matrix_balance
    use scifort_linalg_procrustes, only: orthogonal_procrustes
    use scifort_linalg_subspaces, only: orth,null_space,subspace_angles
    use scifort_linalg_funm, only: funm,funm_real
    use scifort_c_api_generated_balance_real
    use scifort_c_api_generated_subspaces_real
    use scifort_c_api_generated_balance_complex
    use scifort_c_api_generated_subspaces_complex
    use scifort_c_api_generated_procrustes_rr
    use scifort_c_api_generated_subspace_angles_rr
    use scifort_c_api_generated_procrustes_rc
    use scifort_c_api_generated_subspace_angles_rc
    use scifort_c_api_generated_procrustes_cr
    use scifort_c_api_generated_subspace_angles_cr
    use scifort_c_api_generated_procrustes_cc
    use scifort_c_api_generated_subspace_angles_cc
    use scifort_c_api_generated_funm_real_complex
    use scifort_c_api_generated_funm_complex
    use scifort_c_api_generated_funm_real
    implicit none
    block
        ! balance_real.matrix_balance, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        real(c_double) :: c_b(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_t(n,n)
        real(c_double) :: c_t(n,n)
        logical :: n_permute
        logical :: n_scale
        real(dp) :: n_scale_factors(n)
        real(c_double) :: c_scale_factors(n)
        integer :: n_permutation(n)
        integer(c_int) :: c_permutation(n)
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_b=-71
        c_status=-71
        c_t=-71
        n_permute=.true.
        n_scale=.true.
        c_scale_factors=-71
        c_permutation=-71
        call matrix_balance( &
            a=n_a, &
            b=n_b, &
            status=n_status, &
            t=n_t, &
            permute=n_permute, &
            scale=n_scale, &
            scale_factors=n_scale_factors, &
            permutation=n_permutation)
        if (n_status/=0) error stop 2
        call scifort_balance_real_matrix_balance_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            status=c_status, &
            t=c_t, &
            permute=1_c_int, &
            scale=1_c_int, &
            scale_factors=c_scale_factors, &
            permutation=c_permutation)
        if (c_status/=0) error stop 3
        if (any(c_b/=n_b)) error stop 4
        if (any(c_t/=n_t)) error stop 4
        if (any(c_scale_factors/=n_scale_factors)) error stop 4
        if (any(c_permutation/=n_permutation)) error stop 4
    end block
    block
        ! subspaces_real.null_space_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp), allocatable :: native_values(:,:)
        real(dp) :: n_a(m,n)
        real(dp) :: n_z(n,k)
        real(c_double) :: c_z(n,k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        c_z=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        call null_space(n_a,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values,2)
        n_z=0
        n_z(:,1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspaces_real_null_space_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            z=c_z, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_z/=n_z)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! subspaces_real.orth_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp), allocatable :: native_values(:,:)
        real(dp) :: n_a(m,n)
        real(dp) :: n_q(m,k)
        real(c_double) :: c_q(m,k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        c_q=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        call orth(n_a,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values,2)
        n_q=0
        n_q(:,1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspaces_real_orth_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            q=c_q, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_q/=n_q)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! balance_complex.matrix_balance, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_t(n,n)
        real(c_double) :: c_t(2,n,n)
        logical :: n_permute
        logical :: n_scale
        real(dp) :: n_scale_factors(n)
        real(c_double) :: c_scale_factors(n)
        integer :: n_permutation(n)
        integer(c_int) :: c_permutation(n)
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_b=-71
        c_status=-71
        c_t=-71
        n_permute=.true.
        n_scale=.true.
        c_scale_factors=-71
        c_permutation=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call matrix_balance( &
            a=n_a, &
            b=n_b, &
            status=n_status, &
            t=n_t, &
            permute=n_permute, &
            scale=n_scale, &
            scale_factors=n_scale_factors, &
            permutation=n_permutation)
        if (n_status/=0) error stop 2
        call scifort_balance_complex_matrix_balance_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            status=c_status, &
            t=c_t, &
            permute=1_c_int, &
            scale=1_c_int, &
            scale_factors=c_scale_factors, &
            permutation=c_permutation)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_b(1,:,:),c_b(2,:,:),kind=dp)/=n_b)) error stop 4
        if (any(cmplx(c_t(1,:,:),c_t(2,:,:),kind=dp)/=n_t)) error stop 4
        if (any(c_scale_factors/=n_scale_factors)) error stop 4
        if (any(c_permutation/=n_permutation)) error stop 4
    end block
    block
        ! subspaces_complex.null_space_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        complex(dp), allocatable :: native_values(:,:)
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_z(n,k)
        real(c_double) :: c_z(2,n,k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        c_z=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call null_space(n_a,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values,2)
        n_z=0
        n_z(:,1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspaces_complex_null_space_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            z=c_z, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! subspaces_complex.orth_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        complex(dp), allocatable :: native_values(:,:)
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_q(m,k)
        real(c_double) :: c_q(2,m,k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        c_q=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call orth(n_a,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values,2)
        n_q=0
        n_q(:,1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspaces_complex_orth_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            q=c_q, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! procrustes_rr.orthogonal_procrustes, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp) :: n_a(m,n)
        real(dp) :: n_b(m,n)
        real(dp) :: n_r(n,n)
        real(c_double) :: c_r(n,n)
        real(dp) :: n_scale_factor
        real(c_double) :: c_scale_factor
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=1._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=real(i+1,dp)
        end do
        c_r=-71
        c_scale_factor=-71
        c_status=-71
        n_max_sweeps=0
        call orthogonal_procrustes( &
            a=n_a, &
            b=n_b, &
            r=n_r, &
            scale_factor=n_scale_factor, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_procrustes_rr_orthogonal_procrustes_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            r=c_r, &
            scale_factor=c_scale_factor, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_r/=n_r)) error stop 4
        if (c_scale_factor/=n_scale_factor) error stop 4
    end block
    block
        ! subspace_angles_rr.subspace_angles_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp), allocatable :: native_values(:)
        real(dp) :: n_a(m,n)
        real(dp) :: n_b(m,p)
        real(dp) :: n_angles(k)
        real(c_double) :: c_angles(k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=merge(real(i,dp),0._dp,i>1)
        end do
        c_angles=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        call subspace_angles(n_a,n_b,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values)
        n_angles=0
        n_angles(1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspace_angles_rr_subspace_angles_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            p=int(p,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            b=n_b, &
            angles=c_angles, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_angles/=n_angles)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! procrustes_rc.orthogonal_procrustes, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp) :: n_a(m,n)
        complex(dp) :: n_b(m,n)
        real(c_double) :: c_b(2,m,n)
        complex(dp) :: n_r(n,n)
        real(c_double) :: c_r(2,n,n)
        real(dp) :: n_scale_factor
        real(c_double) :: c_scale_factor
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=1._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=real(i+1,dp)
        end do
        c_r=-71
        c_scale_factor=-71
        c_status=-71
        n_max_sweeps=0
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call orthogonal_procrustes( &
            a=n_a, &
            b=n_b, &
            r=n_r, &
            scale_factor=n_scale_factor, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_procrustes_rc_orthogonal_procrustes_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            r=c_r, &
            scale_factor=c_scale_factor, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_r(1,:,:),c_r(2,:,:),kind=dp)/=n_r)) error stop 4
        if (c_scale_factor/=n_scale_factor) error stop 4
    end block
    block
        ! subspace_angles_rc.subspace_angles_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp), allocatable :: native_values(:)
        real(dp) :: n_a(m,n)
        complex(dp) :: n_b(m,p)
        real(c_double) :: c_b(2,m,p)
        real(dp) :: n_angles(k)
        real(c_double) :: c_angles(k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=merge(real(i,dp),0._dp,i>1)
        end do
        c_angles=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call subspace_angles(n_a,n_b,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values)
        n_angles=0
        n_angles(1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspace_angles_rc_subspace_angles_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            p=int(p,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            b=c_b, &
            angles=c_angles, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_angles/=n_angles)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! procrustes_cr.orthogonal_procrustes, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        real(dp) :: n_b(m,n)
        complex(dp) :: n_r(n,n)
        real(c_double) :: c_r(2,n,n)
        real(dp) :: n_scale_factor
        real(c_double) :: c_scale_factor
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=1._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=real(i+1,dp)
        end do
        c_r=-71
        c_scale_factor=-71
        c_status=-71
        n_max_sweeps=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call orthogonal_procrustes( &
            a=n_a, &
            b=n_b, &
            r=n_r, &
            scale_factor=n_scale_factor, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_procrustes_cr_orthogonal_procrustes_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            b=n_b, &
            r=c_r, &
            scale_factor=c_scale_factor, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_r(1,:,:),c_r(2,:,:),kind=dp)/=n_r)) error stop 4
        if (c_scale_factor/=n_scale_factor) error stop 4
    end block
    block
        ! subspace_angles_cr.subspace_angles_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp), allocatable :: native_values(:)
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        real(dp) :: n_b(m,p)
        real(dp) :: n_angles(k)
        real(c_double) :: c_angles(k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=merge(real(i,dp),0._dp,i>1)
        end do
        c_angles=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call subspace_angles(n_a,n_b,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values)
        n_angles=0
        n_angles(1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspace_angles_cr_subspace_angles_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            p=int(p,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            b=n_b, &
            angles=c_angles, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_angles/=n_angles)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! procrustes_cc.orthogonal_procrustes, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_b(m,n)
        real(c_double) :: c_b(2,m,n)
        complex(dp) :: n_r(n,n)
        real(c_double) :: c_r(2,n,n)
        real(dp) :: n_scale_factor
        real(c_double) :: c_scale_factor
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=1._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=real(i+1,dp)
        end do
        c_r=-71
        c_scale_factor=-71
        c_status=-71
        n_max_sweeps=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call orthogonal_procrustes( &
            a=n_a, &
            b=n_b, &
            r=n_r, &
            scale_factor=n_scale_factor, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_procrustes_cc_orthogonal_procrustes_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            r=c_r, &
            scale_factor=c_scale_factor, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_r(1,:,:),c_r(2,:,:),kind=dp)/=n_r)) error stop 4
        if (c_scale_factor/=n_scale_factor) error stop 4
    end block
    block
        ! subspace_angles_cc.subspace_angles_bounded, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp), allocatable :: native_values(:)
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_b(m,p)
        real(c_double) :: c_b(2,m,p)
        real(dp) :: n_angles(k)
        real(c_double) :: c_angles(k)
        integer :: n_count
        integer(c_int) :: c_count
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_rcond
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=merge(real(i,dp),0._dp,i<3)
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=merge(real(i,dp),0._dp,i>1)
        end do
        c_angles=-71
        c_count=-71
        c_status=-71
        n_rcond=0
        n_max_sweeps=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call subspace_angles(n_a,n_b,native_values,n_status)
        if (n_status/=0) error stop 2
        n_count=size(native_values)
        n_angles=0
        n_angles(1:n_count)=native_values
        if (n_status/=0) error stop 2
        call scifort_subspace_angles_cc_subspace_angles_bounded_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            p=int(p,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            b=c_b, &
            angles=c_angles, &
            count=c_count, &
            status=c_status, &
            has_rcond=0_c_int, &
            rcond=n_rcond, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_angles/=n_angles)) error stop 4
        if (c_count/=n_count) error stop 4
    end block
    block
        ! funm_real_complex.funm, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp) :: n_a(n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_commutator_residual
        real(c_double) :: c_commutator_residual
        real(dp) :: n_separation_tol
        integer :: n_taylor_max_order
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        c_commutator_residual=-71
        n_separation_tol=0
        n_taylor_max_order=0
        call funm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            commutator_residual=n_commutator_residual, &
            func=reference_function)
        if (n_status/=0) error stop 2
        call scifort_funm_real_complex_funm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            func=c_funloc(c_function), &
            func_context=c_null_ptr, &
            x=c_x, &
            status=c_status, &
            commutator_residual=c_commutator_residual, &
            has_separation_tol=0_c_int, &
            separation_tol=n_separation_tol, &
            derivative=c_null_funptr, &
            derivative_context=c_null_ptr, &
            has_taylor_max_order=0_c_int, &
            taylor_max_order=n_taylor_max_order)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_commutator_residual/=n_commutator_residual) error stop 4
    end block
    block
        ! funm_real_complex.funm, option 1.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp) :: n_a(n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_commutator_residual
        real(c_double) :: c_commutator_residual
        real(dp) :: n_separation_tol
        integer :: n_taylor_max_order
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        c_commutator_residual=-71
        n_separation_tol=0
        n_taylor_max_order=0
        call funm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            commutator_residual=n_commutator_residual, &
            func=reference_function, &
            derivative=reference_derivative)
        if (n_status/=0) error stop 2
        call scifort_funm_real_complex_funm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            func=c_funloc(c_function), &
            func_context=c_null_ptr, &
            x=c_x, &
            status=c_status, &
            commutator_residual=c_commutator_residual, &
            has_separation_tol=0_c_int, &
            separation_tol=n_separation_tol, &
            derivative=c_funloc(c_derivative), &
            derivative_context=c_null_ptr, &
            has_taylor_max_order=0_c_int, &
            taylor_max_order=n_taylor_max_order)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_commutator_residual/=n_commutator_residual) error stop 4
    end block
    block
        ! funm_complex.funm, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_commutator_residual
        real(c_double) :: c_commutator_residual
        real(dp) :: n_separation_tol
        integer :: n_taylor_max_order
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        c_commutator_residual=-71
        n_separation_tol=0
        n_taylor_max_order=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call funm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            commutator_residual=n_commutator_residual, &
            func=reference_function)
        if (n_status/=0) error stop 2
        call scifort_funm_complex_funm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            func=c_funloc(c_function), &
            func_context=c_null_ptr, &
            x=c_x, &
            status=c_status, &
            commutator_residual=c_commutator_residual, &
            has_separation_tol=0_c_int, &
            separation_tol=n_separation_tol, &
            derivative=c_null_funptr, &
            derivative_context=c_null_ptr, &
            has_taylor_max_order=0_c_int, &
            taylor_max_order=n_taylor_max_order)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_commutator_residual/=n_commutator_residual) error stop 4
    end block
    block
        ! funm_complex.funm, option 1.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_commutator_residual
        real(c_double) :: c_commutator_residual
        real(dp) :: n_separation_tol
        integer :: n_taylor_max_order
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        c_commutator_residual=-71
        n_separation_tol=0
        n_taylor_max_order=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call funm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            commutator_residual=n_commutator_residual, &
            func=reference_function, &
            derivative=reference_derivative)
        if (n_status/=0) error stop 2
        call scifort_funm_complex_funm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            func=c_funloc(c_function), &
            func_context=c_null_ptr, &
            x=c_x, &
            status=c_status, &
            commutator_residual=c_commutator_residual, &
            has_separation_tol=0_c_int, &
            separation_tol=n_separation_tol, &
            derivative=c_funloc(c_derivative), &
            derivative_context=c_null_ptr, &
            has_taylor_max_order=0_c_int, &
            taylor_max_order=n_taylor_max_order)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_commutator_residual/=n_commutator_residual) error stop 4
    end block
    block
        ! funm_real.funm_real, option 0.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_commutator_residual
        real(c_double) :: c_commutator_residual
        real(dp) :: n_separation_tol
        integer :: n_taylor_max_order
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        c_commutator_residual=-71
        n_separation_tol=0
        n_taylor_max_order=0
        call funm_real( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            commutator_residual=n_commutator_residual, &
            func=reference_function)
        if (n_status/=0) error stop 2
        call scifort_funm_real_funm_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            func=c_funloc(c_function), &
            func_context=c_null_ptr, &
            x=c_x, &
            status=c_status, &
            commutator_residual=c_commutator_residual, &
            has_separation_tol=0_c_int, &
            separation_tol=n_separation_tol, &
            derivative=c_null_funptr, &
            derivative_context=c_null_ptr, &
            has_taylor_max_order=0_c_int, &
            taylor_max_order=n_taylor_max_order)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
        if (c_commutator_residual/=n_commutator_residual) error stop 4
    end block
    block
        ! funm_real.funm_real, option 1.
        integer, parameter :: m=3,n=3,p=3,k=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_commutator_residual
        real(c_double) :: c_commutator_residual
        real(dp) :: n_separation_tol
        integer :: n_taylor_max_order
        n_a=0
        do i=1,n
            n_a(i,i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        c_commutator_residual=-71
        n_separation_tol=0
        n_taylor_max_order=0
        call funm_real( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            commutator_residual=n_commutator_residual, &
            func=reference_function, &
            derivative=reference_derivative)
        if (n_status/=0) error stop 2
        call scifort_funm_real_funm_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            func=c_funloc(c_function), &
            func_context=c_null_ptr, &
            x=c_x, &
            status=c_status, &
            commutator_residual=c_commutator_residual, &
            has_separation_tol=0_c_int, &
            separation_tol=n_separation_tol, &
            derivative=c_funloc(c_derivative), &
            derivative_context=c_null_ptr, &
            has_taylor_max_order=0_c_int, &
            taylor_max_order=n_taylor_max_order)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
        if (c_commutator_residual/=n_commutator_residual) error stop 4
    end block
    print *, 'Analytic linalg native/C agreement passed for 17 methods'
contains
    function reference_function(z) result(value)
        complex(dp), intent(in) :: z !! scalar evaluation point
        complex(dp) :: value
        value=z*z+1._dp
    end function
    function reference_derivative(z,order) result(value)
        complex(dp), intent(in) :: z !! scalar evaluation point
        integer, intent(in) :: order !! derivative order
        complex(dp) :: value
        value=0
        if (order==1) value=2*z
        if (order==2) value=2
    end function
    function c_function(xr,xi,yr,yi,context) result(status) bind(c)
        real(c_double), value, intent(in) :: xr !! input real component
        real(c_double), value, intent(in) :: xi !! input imaginary component
        real(c_double), intent(out) :: yr !! result real component
        real(c_double), intent(out) :: yi !! result imaginary component
        type(c_ptr), value, intent(in) :: context !! unused caller context
        integer(c_int) :: status
        complex(dp) :: value
        value=reference_function(cmplx(xr,xi,dp))
        yr=real(value,dp)
        yi=aimag(value)
        status=0
    end function
    function c_derivative(xr,xi,order,yr,yi,context) result(status) bind(c)
        real(c_double), value, intent(in) :: xr !! input real component
        real(c_double), value, intent(in) :: xi !! input imaginary component
        integer(c_int), value, intent(in) :: order !! derivative order
        real(c_double), intent(out) :: yr !! result real component
        real(c_double), intent(out) :: yi !! result imaginary component
        type(c_ptr), value, intent(in) :: context !! unused caller context
        integer(c_int) :: status
        complex(dp) :: value
        value=reference_derivative(cmplx(xr,xi,dp),int(order))
        yr=real(value,dp)
        yi=aimag(value)
        status=0
    end function
end program
