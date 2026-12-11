! SPDX-License-Identifier: MIT
program hermitian_native_comparison
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_dense_eigen, only: eigh,eigvalsh
    use scifort_c_api_generated_hermitian_real
    use scifort_c_api_generated_hermitian_complex
    implicit none
    call check_hermitian_real_eigh
    call check_hermitian_real_eigvalsh
    call check_hermitian_complex_eigh
    call check_hermitian_complex_eigvalsh
    print *, 'Hermitian native/C exact agreement passed for four overloads'
contains
    subroutine check_hermitian_real_eigh
        integer, parameter :: n=3
        integer :: mass_mode,selection,vector_mode,k,code,count,i
        integer(c_int) :: c_code,c_count,idx(2)
        integer, allocatable :: indices(:)
        real(dp), allocatable :: bounds(:),w(:)
        real(c_double) :: interval(2)
        real(c_double), allocatable :: cw(:)
        real(dp) :: a(n,n),b(n,n)
        real(dp), allocatable :: mass(:,:)
        real(dp), allocatable :: z(:,:)
        real(c_double), allocatable :: cz(:,:)
        a=0
        b=0
        do i=1,n
            a(i,i)=i+1
            b(i,i)=i+2
        end do
        a(1,2)=.1_dp
        a(2,1)=.1_dp
        b(1,2)=.05_dp
        b(2,1)=.05_dp
        do mass_mode=0,1
            if (mass_mode==1) allocate(mass,source=b)
            do selection=0,3
                k=3
                if (selection==1) k=2
                if (selection==3) k=1
                idx=[-99_c_int,-99_c_int]
                interval=0
                if (selection==1) then
                    allocate(indices(2))
                    indices=[1,2]
                    idx=int(indices,c_int)
                else if (selection>=2) then
                    allocate(bounds(2))
                    bounds=[0.0_dp,100.0_dp]
                    interval=bounds
                end if
                allocate(w(k),cw(k))
                do vector_mode=0,1
                    if (vector_mode==1) allocate(z(n,k))
                    allocate(cz(n,k))
                    cz=-71
                    call eigh( &
                        a=a, &
                        w=w, &
                        status=code, &
                        lower=.true., &
                        subset_by_index=indices, &
                        b=mass, &
                        subset_by_value=bounds, &
                        num_selected=count, &
                        z=z)
                    call scifort_eigh_f64( &
                        n=int(n,c_int), &
                        k=int(k,c_int), &
                        j=int(k,c_int), &
                        p=2_c_int, &
                        q=2_c_int, &
                        a=a, &
                        w=cw, &
                        status=c_code, &
                        want_z=int(vector_mode,c_int), &
                        z=cz, &
                        lower=1_c_int, &
                        has_subset_index=merge(1_c_int,0_c_int,selection==1), &
                        subset_by_index=idx, &
                        has_max_iterations=0_c_int, &
                        max_iterations=0_c_int, &
                        has_b=int(mass_mode,c_int), &
                        b=b, &
                        has_problem_type=0_c_int, &
                        problem_type=9_c_int, &
                        has_subset_value=merge(1_c_int,0_c_int,selection>=2), &
                        subset_by_value=interval, &
                        num_selected=c_count)
                    if (code/=c_code .or. count/=c_count) error stop 1
                    if (any(w/=cw)) error stop 2
                    if (selection==3 .and. (code/=1 .or. count/=3)) error stop 3
                    if (selection/=3 .and. code/=0) error stop 4
                    if (vector_mode==1 .and. code==0) then
                        if (any(cz/=z)) error stop 5
                    else
                        if (any(cz/=-71)) error stop 6
                    end if
                    if (allocated(z)) deallocate(z)
                    deallocate(cz)
                end do
                deallocate(w,cw)
                if (allocated(indices)) deallocate(indices)
                if (allocated(bounds)) deallocate(bounds)
            end do
            if (allocated(mass)) deallocate(mass)
        end do
    end subroutine check_hermitian_real_eigh
    subroutine check_hermitian_real_eigvalsh
        integer, parameter :: n=3
        integer :: mass_mode,selection,vector_mode,k,code,count,i
        integer(c_int) :: c_code,c_count,idx(2)
        integer, allocatable :: indices(:)
        real(dp), allocatable :: bounds(:),w(:)
        real(c_double) :: interval(2)
        real(c_double), allocatable :: cw(:)
        real(dp) :: a(n,n),b(n,n)
        real(dp), allocatable :: mass(:,:)
        a=0
        b=0
        do i=1,n
            a(i,i)=i+1
            b(i,i)=i+2
        end do
        a(1,2)=.1_dp
        a(2,1)=.1_dp
        b(1,2)=.05_dp
        b(2,1)=.05_dp
        do mass_mode=0,1
            if (mass_mode==1) allocate(mass,source=b)
            do selection=0,3
                k=3
                if (selection==1) k=2
                if (selection==3) k=1
                idx=[-99_c_int,-99_c_int]
                interval=0
                if (selection==1) then
                    allocate(indices(2))
                    indices=[1,2]
                    idx=int(indices,c_int)
                else if (selection>=2) then
                    allocate(bounds(2))
                    bounds=[0.0_dp,100.0_dp]
                    interval=bounds
                end if
                allocate(w(k),cw(k))
                do vector_mode=0,0
                    call eigvalsh( &
                        a=a, &
                        w=w, &
                        status=code, &
                        lower=.true., &
                        subset_by_index=indices, &
                        b=mass, &
                        subset_by_value=bounds, &
                        num_selected=count)
                    call scifort_eigvalsh_f64( &
                        n=int(n,c_int), &
                        k=int(k,c_int), &
                        p=2_c_int, &
                        q=2_c_int, &
                        a=a, &
                        w=cw, &
                        status=c_code, &
                        lower=1_c_int, &
                        has_subset_index=merge(1_c_int,0_c_int,selection==1), &
                        subset_by_index=idx, &
                        has_max_iterations=0_c_int, &
                        max_iterations=0_c_int, &
                        has_b=int(mass_mode,c_int), &
                        b=b, &
                        has_problem_type=0_c_int, &
                        problem_type=9_c_int, &
                        has_subset_value=merge(1_c_int,0_c_int,selection>=2), &
                        subset_by_value=interval, &
                        num_selected=c_count)
                    if (code/=c_code .or. count/=c_count) error stop 1
                    if (any(w/=cw)) error stop 2
                    if (selection==3 .and. (code/=1 .or. count/=3)) error stop 3
                    if (selection/=3 .and. code/=0) error stop 4
                end do
                deallocate(w,cw)
                if (allocated(indices)) deallocate(indices)
                if (allocated(bounds)) deallocate(bounds)
            end do
            if (allocated(mass)) deallocate(mass)
        end do
    end subroutine check_hermitian_real_eigvalsh
    subroutine check_hermitian_complex_eigh
        integer, parameter :: n=3
        integer :: mass_mode,selection,vector_mode,k,code,count,i
        integer(c_int) :: c_code,c_count,idx(2)
        integer, allocatable :: indices(:)
        real(dp), allocatable :: bounds(:),w(:)
        real(c_double) :: interval(2)
        real(c_double), allocatable :: cw(:)
        complex(dp) :: a(n,n),b(n,n)
        complex(dp), allocatable :: mass(:,:)
        complex(dp), allocatable :: z(:,:)
        real(c_double) :: ca(2,n,n),cb(2,n,n)
        real(c_double), allocatable :: cz(:,:,:)
        a=0
        b=0
        do i=1,n
            a(i,i)=i+1
            b(i,i)=i+2
        end do
        a(1,2)=cmplx(.1_dp,.2_dp,dp)
        b(1,2)=cmplx(.05_dp,.02_dp,dp)
        a(2,1)=conjg(a(1,2))
        b(2,1)=conjg(b(1,2))
        ca(1,:,:)=real(a,dp)
        ca(2,:,:)=aimag(a)
        cb(1,:,:)=real(b,dp)
        cb(2,:,:)=aimag(b)
        do mass_mode=0,1
            if (mass_mode==1) allocate(mass,source=b)
            do selection=0,3
                k=3
                if (selection==1) k=2
                if (selection==3) k=1
                idx=[-99_c_int,-99_c_int]
                interval=0
                if (selection==1) then
                    allocate(indices(2))
                    indices=[1,2]
                    idx=int(indices,c_int)
                else if (selection>=2) then
                    allocate(bounds(2))
                    bounds=[0.0_dp,100.0_dp]
                    interval=bounds
                end if
                allocate(w(k),cw(k))
                do vector_mode=0,1
                    if (vector_mode==1) allocate(z(n,k))
                    allocate(cz(2,n,k))
                    cz=-71
                    call eigh( &
                        a=a, &
                        w=w, &
                        status=code, &
                        lower=.true., &
                        subset_by_index=indices, &
                        b=mass, &
                        subset_by_value=bounds, &
                        num_selected=count, &
                        z=z)
                    call scifort_complex_eigh_f64( &
                        n=int(n,c_int), &
                        k=int(k,c_int), &
                        j=int(k,c_int), &
                        p=2_c_int, &
                        q=2_c_int, &
                        a=ca, &
                        w=cw, &
                        status=c_code, &
                        want_z=int(vector_mode,c_int), &
                        z=cz, &
                        lower=1_c_int, &
                        has_subset_index=merge(1_c_int,0_c_int,selection==1), &
                        subset_by_index=idx, &
                        has_max_iterations=0_c_int, &
                        max_iterations=0_c_int, &
                        has_b=int(mass_mode,c_int), &
                        b=cb, &
                        has_problem_type=0_c_int, &
                        problem_type=9_c_int, &
                        has_subset_value=merge(1_c_int,0_c_int,selection>=2), &
                        subset_by_value=interval, &
                        num_selected=c_count)
                    if (code/=c_code .or. count/=c_count) error stop 1
                    if (any(w/=cw)) error stop 2
                    if (selection==3 .and. (code/=1 .or. count/=3)) error stop 3
                    if (selection/=3 .and. code/=0) error stop 4
                    if (vector_mode==1 .and. code==0) then
                        if (any(cmplx(cz(1,:,:),cz(2,:,:),kind=dp)/=z)) error stop 5
                    else
                        if (any(cz/=-71)) error stop 6
                    end if
                    if (allocated(z)) deallocate(z)
                    deallocate(cz)
                end do
                deallocate(w,cw)
                if (allocated(indices)) deallocate(indices)
                if (allocated(bounds)) deallocate(bounds)
            end do
            if (allocated(mass)) deallocate(mass)
        end do
    end subroutine check_hermitian_complex_eigh
    subroutine check_hermitian_complex_eigvalsh
        integer, parameter :: n=3
        integer :: mass_mode,selection,vector_mode,k,code,count,i
        integer(c_int) :: c_code,c_count,idx(2)
        integer, allocatable :: indices(:)
        real(dp), allocatable :: bounds(:),w(:)
        real(c_double) :: interval(2)
        real(c_double), allocatable :: cw(:)
        complex(dp) :: a(n,n),b(n,n)
        complex(dp), allocatable :: mass(:,:)
        real(c_double) :: ca(2,n,n),cb(2,n,n)
        a=0
        b=0
        do i=1,n
            a(i,i)=i+1
            b(i,i)=i+2
        end do
        a(1,2)=cmplx(.1_dp,.2_dp,dp)
        b(1,2)=cmplx(.05_dp,.02_dp,dp)
        a(2,1)=conjg(a(1,2))
        b(2,1)=conjg(b(1,2))
        ca(1,:,:)=real(a,dp)
        ca(2,:,:)=aimag(a)
        cb(1,:,:)=real(b,dp)
        cb(2,:,:)=aimag(b)
        do mass_mode=0,1
            if (mass_mode==1) allocate(mass,source=b)
            do selection=0,3
                k=3
                if (selection==1) k=2
                if (selection==3) k=1
                idx=[-99_c_int,-99_c_int]
                interval=0
                if (selection==1) then
                    allocate(indices(2))
                    indices=[1,2]
                    idx=int(indices,c_int)
                else if (selection>=2) then
                    allocate(bounds(2))
                    bounds=[0.0_dp,100.0_dp]
                    interval=bounds
                end if
                allocate(w(k),cw(k))
                do vector_mode=0,0
                    call eigvalsh( &
                        a=a, &
                        w=w, &
                        status=code, &
                        lower=.true., &
                        subset_by_index=indices, &
                        b=mass, &
                        subset_by_value=bounds, &
                        num_selected=count)
                    call scifort_complex_eigvalsh_f64( &
                        n=int(n,c_int), &
                        k=int(k,c_int), &
                        p=2_c_int, &
                        q=2_c_int, &
                        a=ca, &
                        w=cw, &
                        status=c_code, &
                        lower=1_c_int, &
                        has_subset_index=merge(1_c_int,0_c_int,selection==1), &
                        subset_by_index=idx, &
                        has_max_iterations=0_c_int, &
                        max_iterations=0_c_int, &
                        has_b=int(mass_mode,c_int), &
                        b=cb, &
                        has_problem_type=0_c_int, &
                        problem_type=9_c_int, &
                        has_subset_value=merge(1_c_int,0_c_int,selection>=2), &
                        subset_by_value=interval, &
                        num_selected=c_count)
                    if (code/=c_code .or. count/=c_count) error stop 1
                    if (any(w/=cw)) error stop 2
                    if (selection==3 .and. (code/=1 .or. count/=3)) error stop 3
                    if (selection/=3 .and. code/=0) error stop 4
                end do
                deallocate(w,cw)
                if (allocated(indices)) deallocate(indices)
                if (allocated(bounds)) deallocate(bounds)
            end do
            if (allocated(mass)) deallocate(mass)
        end do
    end subroutine check_hermitian_complex_eigvalsh
end program
