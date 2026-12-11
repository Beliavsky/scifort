! SPDX-License-Identifier: MIT
program test_linalg_interpolative_seed_bounds
    use iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_linalg_interpolative_random, only: randomized_interp_decomp
    use scifort_linalg_interpolative_svd_random, only: randomized_interpolative_svd
    use scifort_linalg_interpolative_operator, only: randomized_interp_decomp_operator, &
        randomized_interp_decomp_operator_complex
    use scifort_linalg_interpolative_svd_operator, only: randomized_interpolative_svd_operator
    implicit none
    integer, parameter :: m=5,n=4,k=2
    integer(int64), parameter :: p=2147483646_int64
    integer(int64), parameter :: seeds(9)=[-huge(0_int64)-1_int64,-huge(0_int64), &
        -p-1_int64,-p,-1_int64,0_int64,1_int64,p,huge(0_int64)]
    ! Canonical nonnegative residues computed with Python arbitrary-precision integers.
    integer(int64), parameter :: canonical(9)=[2147483638_int64,2147483639_int64, &
        2147483645_int64,0_int64,2147483645_int64,0_int64,1_int64,0_int64,7_int64]
    real(dp), parameter :: a(m,n)=reshape([1._dp,0._dp,2._dp,1._dp,3._dp, &
        2._dp,2._dp,0._dp,-2._dp,1._dp,0._dp,3._dp,1._dp,0._dp,-1._dp, &
        3._dp,4._dp,-1._dp,1._dp,0._dp],[m,n])
    complex(dp), parameter :: ca(m,n)=cmplx(a,.125_dp*a(:,n:1:-1),dp)
    integer, allocatable :: idx(:),refidx(:)
    real(dp), allocatable :: proj(:,:),refproj(:,:)
    complex(dp), allocatable :: cproj(:,:),crefproj(:,:)
    real(dp) :: u(m,k),s(k),v(n,k),ru(m,k),rs(k),rv(n,k)
    complex(dp) :: cu(m,k),cv(n,k),cru(m,k),crv(n,k)
    integer :: i,status

    do i=1,size(seeds)
        call randomized_interp_decomp(a,k,idx,proj,status,seed=seeds(i),oversampling=0)
        call check(status==0,'real dense ID seed')
        call randomized_interp_decomp(a,k,refidx,refproj,status,seed=canonical(i),oversampling=0)
        call check(status==0,'real dense ID canonical')
        call check(all(idx==refidx).and.all(proj==refproj),'real dense ID stream')
        call randomized_interp_decomp(ca,k,idx,cproj,status,seed=seeds(i),oversampling=0)
        call check(status==0,'complex dense ID seed')
        call randomized_interp_decomp(ca,k,refidx,crefproj,status,seed=canonical(i),oversampling=0)
        call check(status==0,'complex dense ID canonical')
        call check(all(idx==refidx).and.all(cproj==crefproj),'complex dense ID stream')
        call randomized_interpolative_svd(a,k,u,s,v,status,seed=seeds(i),oversampling=0)
        call check(status==0,'real dense SVD seed')
        call randomized_interpolative_svd(a,k,ru,rs,rv,status,seed=canonical(i),oversampling=0)
        call check(status==0,'real dense SVD canonical')
        call check(all(u==ru).and.all(s==rs).and.all(v==rv),'real dense SVD stream')
        call randomized_interpolative_svd(ca,k,cu,s,cv,status,seed=seeds(i),oversampling=0)
        call check(status==0,'complex dense SVD seed')
        call randomized_interpolative_svd(ca,k,cru,rs,crv,status,seed=canonical(i),oversampling=0)
        call check(status==0,'complex dense SVD canonical')
        call check(all(cu==cru).and.all(s==rs).and.all(cv==crv),'complex dense SVD stream')
        call randomized_interp_decomp_operator(m,n,k,forward,adjoint,idx,proj,status, &
            seed=seeds(i),oversampling=0)
        call check(status==0,'real operator ID seed')
        call randomized_interp_decomp_operator(m,n,k,forward,adjoint,refidx,refproj,status, &
            seed=canonical(i),oversampling=0)
        call check(status==0,'real operator ID canonical')
        call check(all(idx==refidx).and.all(proj==refproj),'real operator ID stream')
        call randomized_interp_decomp_operator_complex(m,n,k,cforward,cadjoint,idx,cproj,status, &
            seed=seeds(i),oversampling=0)
        call check(status==0,'complex operator ID seed')
        call randomized_interp_decomp_operator_complex(m,n,k,cforward,cadjoint,refidx,crefproj,status, &
            seed=canonical(i),oversampling=0)
        call check(status==0,'complex operator ID canonical')
        call check(all(idx==refidx).and.all(cproj==crefproj),'complex operator ID stream')
        call randomized_interpolative_svd_operator(m,n,k,forward,adjoint,u,s,v,status, &
            seed=seeds(i),oversampling=0)
        call check(status==0,'real operator SVD seed')
        call randomized_interpolative_svd_operator(m,n,k,forward,adjoint,ru,rs,rv,status, &
            seed=canonical(i),oversampling=0)
        call check(status==0,'real operator SVD canonical')
        call check(all(u==ru).and.all(s==rs).and.all(v==rv),'real operator SVD stream')
        call randomized_interpolative_svd_operator(m,n,k,cforward,cadjoint,cu,s,cv,status, &
            seed=seeds(i),oversampling=0)
        call check(status==0,'complex operator SVD seed')
        call randomized_interpolative_svd_operator(m,n,k,cforward,cadjoint,cru,rs,crv,status, &
            seed=canonical(i),oversampling=0)
        call check(status==0,'complex operator SVD canonical')
        call check(all(cu==cru).and.all(s==rs).and.all(cv==crv),'complex operator SVD stream')
    end do
    print *, 'test_linalg_interpolative_seed_bounds: PASS'
contains
    subroutine forward(x,y,status)
        !! Apply the immutable m-by-n real test matrix.
        real(dp), intent(in) :: x(:) !! shape (n); source vector
        real(dp), intent(out) :: y(:) !! shape (m); product vector
        integer, intent(out) :: status !! zero on success
        y=matmul(a,x)
        status=0
    end subroutine forward
    subroutine adjoint(x,y,status)
        !! Apply the transpose of the immutable m-by-n real test matrix.
        real(dp), intent(in) :: x(:) !! shape (m); source vector
        real(dp), intent(out) :: y(:) !! shape (n); transpose product
        integer, intent(out) :: status !! zero on success
        y=matmul(transpose(a),x)
        status=0
    end subroutine adjoint
    subroutine cforward(x,y,status)
        !! Apply the immutable m-by-n complex test matrix.
        complex(dp), intent(in) :: x(:) !! shape (n); source vector
        complex(dp), intent(out) :: y(:) !! shape (m); product vector
        integer, intent(out) :: status !! zero on success
        y=matmul(ca,x)
        status=0
    end subroutine cforward
    subroutine cadjoint(x,y,status)
        !! Apply the adjoint of the immutable m-by-n complex test matrix.
        complex(dp), intent(in) :: x(:) !! shape (m); source vector
        complex(dp), intent(out) :: y(:) !! shape (n); adjoint product
        integer, intent(out) :: status !! zero on success
        y=matmul(conjg(transpose(ca)),x)
        status=0
    end subroutine cadjoint
    subroutine check(condition,label)
        logical, intent(in) :: condition !! required assertion
        character(*), intent(in) :: label !! diagnostic on failure
        if (.not. condition) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine check
end program test_linalg_interpolative_seed_bounds
