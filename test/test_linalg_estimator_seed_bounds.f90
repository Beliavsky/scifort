! SPDX-License-Identifier: MIT
program test_linalg_estimator_seed_bounds
    use iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_linalg_spectral_norm, only: estimate_spectral_norm,estimate_spectral_norm_diff, &
        estimate_spectral_norm_operator,estimate_spectral_norm_operator_complex, &
        estimate_spectral_norm_diff_operator,estimate_spectral_norm_diff_operator_complex
    use scifort_linalg_estimate_rank, only: estimate_rank,estimate_rank_operator,estimate_rank_operator_complex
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
    real(dp), parameter :: b(m,n)=.25_dp*a
    complex(dp), parameter :: cb(m,n)=.25_dp*ca
    real(dp) :: value,reference
    integer :: i,status,rank,reference_rank
    do i=1,size(seeds)
        call estimate_spectral_norm( &
            a,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm( &
            a,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_spectral_norm( &
            ca,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm( &
            ca,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_spectral_norm_diff( &
            a,b,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm_diff( &
            a,b,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_spectral_norm_diff( &
            ca,cb,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm_diff( &
            ca,cb,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_spectral_norm_operator( &
            m,n,forward,adjoint,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm_operator( &
            m,n,forward,adjoint,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_spectral_norm_operator_complex( &
            m,n,cforward,cadjoint,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm_operator_complex( &
            m,n,cforward,cadjoint,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_spectral_norm_diff_operator( &
            m,n,forward,adjoint,bforward,badjoint,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm_diff_operator( &
            m,n,forward,adjoint,bforward,badjoint,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_spectral_norm_diff_operator_complex( &
            m,n,cforward,cadjoint,cbforward,cbadjoint,value,status,its=3,seed=seeds(i))
        call check(status==0,'norm seed')
        call estimate_spectral_norm_diff_operator_complex( &
            m,n,cforward,cadjoint,cbforward,cbadjoint,reference,status,its=3,seed=canonical(i))
        call check(status==0,'norm canonical')
        call check(value==reference,'norm canonical stream')
        call estimate_rank(a,1e-8_dp,rank,status,seed=seeds(i),oversampling=3)
        call check(status==0,'rank seed')
        call estimate_rank(a,1e-8_dp,reference_rank,status,seed=canonical(i),oversampling=3)
        call check(status==0,'rank canonical')
        call check(rank==reference_rank,'rank canonical stream')
        call estimate_rank(ca,1e-8_dp,rank,status,seed=seeds(i),oversampling=3)
        call check(status==0,'rank seed')
        call estimate_rank(ca,1e-8_dp,reference_rank,status,seed=canonical(i),oversampling=3)
        call check(status==0,'rank canonical')
        call check(rank==reference_rank,'rank canonical stream')
        call estimate_rank_operator(m,n,forward,1e-8_dp,rank,status,seed=seeds(i),oversampling=3)
        call check(status==0,'rank seed')
        call estimate_rank_operator(m,n,forward,1e-8_dp,reference_rank,status,seed=canonical(i),oversampling=3)
        call check(status==0,'rank canonical')
        call check(rank==reference_rank,'rank canonical stream')
        call estimate_rank_operator_complex(m,n,cforward,1e-8_dp,rank,status,seed=seeds(i),oversampling=3)
        call check(status==0,'rank seed')
        call estimate_rank_operator_complex(m,n,cforward,1e-8_dp,reference_rank,status,seed=canonical(i),oversampling=3)
        call check(status==0,'rank canonical')
        call check(rank==reference_rank,'rank canonical stream')
    end do
    print *, 'test_linalg_estimator_seed_bounds: PASS'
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
    subroutine bforward(x,y,status)
        !! Apply the immutable test matrix or its adjoint.
        real(dp), intent(in) :: x(:) !! shape (n); source vector
        real(dp), intent(out) :: y(:) !! shape (m); product vector
        integer, intent(out) :: status !! zero on success
        y=matmul(b,x)
        status=0
    end subroutine bforward
    subroutine badjoint(x,y,status)
        !! Apply the immutable test matrix or its adjoint.
        real(dp), intent(in) :: x(:) !! shape (m); source vector
        real(dp), intent(out) :: y(:) !! shape (n); product vector
        integer, intent(out) :: status !! zero on success
        y=matmul(transpose(b),x)
        status=0
    end subroutine badjoint
    subroutine cbforward(x,y,status)
        !! Apply the immutable test matrix or its adjoint.
        complex(dp), intent(in) :: x(:) !! shape (n); source vector
        complex(dp), intent(out) :: y(:) !! shape (m); product vector
        integer, intent(out) :: status !! zero on success
        y=matmul(cb,x)
        status=0
    end subroutine cbforward
    subroutine cbadjoint(x,y,status)
        !! Apply the immutable test matrix or its adjoint.
        complex(dp), intent(in) :: x(:) !! shape (m); source vector
        complex(dp), intent(out) :: y(:) !! shape (n); product vector
        integer, intent(out) :: status !! zero on success
        y=matmul(conjg(transpose(cb)),x)
        status=0
    end subroutine cbadjoint
    subroutine check(condition,label)
        logical, intent(in) :: condition !! required assertion
        character(*), intent(in) :: label !! diagnostic on failure
        if (.not. condition) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine check
end program test_linalg_estimator_seed_bounds
