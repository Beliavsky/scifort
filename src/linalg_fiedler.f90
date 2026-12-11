! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
!
! Symmetric distance matrices following scipy.linalg.fiedler.
! For a complex input the output is real, F(i,j)=abs(a(i)-a(j)).
module scifort_linalg_fiedler
    use scifort_kinds, only : dp
    use scifort_linalg, only : linalg_status_success, linalg_status_invalid_shape, &
        linalg_status_no_convergence
    implicit none
    private

    public :: fiedler

    interface fiedler
        module procedure fiedler_real
        module procedure fiedler_complex
        module procedure fiedler_integer
        module procedure fiedler_real_batch
        module procedure fiedler_complex_batch
        module procedure fiedler_integer_batch
    end interface fiedler

contains

    pure subroutine fiedler_real(a, f, status)
        !! Construct matrices of pairwise absolute differences.
        !! @dimension n = size(a,1)
        !! @require n >= 0
        !! n>=0; matching leading batches may be empty.
        real(dp), intent(in) :: a(:) !! shape (n); input numbers, length n >= 0
        real(dp), intent(out) :: f(:,:) !! shape (n,n); distance matrix
        integer, intent(out) :: status !! success (0) or invalid_shape (1)
        integer :: n, i, j

        f = 0.0_dp
        status = linalg_status_invalid_shape
        n = size(a)
        if (size(f,1) /= n .or. size(f,2) /= n) return
        do j=1,n
            do i=1,j-1
                f(i,j) = abs(a(i)-a(j))
                f(j,i) = f(i,j)
            end do
        end do
        status = linalg_status_success
    end subroutine fiedler_real

    pure subroutine fiedler_complex(a, f, status)
        !! Construct matrices of pairwise absolute differences.
        !! @dimension n = size(a,1)
        !! @require n >= 0
        !! n>=0; matching leading batches may be empty.
        complex(dp), intent(in) :: a(:) !! shape (n); complex input numbers, length n >= 0
        real(dp), intent(out) :: f(:,:) !! shape (n,n); real nonnegative distance matrix
        integer, intent(out) :: status !! success (0) or invalid_shape (1)
        integer :: n, i, j

        f = 0.0_dp
        status = linalg_status_invalid_shape
        n = size(a)
        if (size(f,1) /= n .or. size(f,2) /= n) return
        do j=1,n
            do i=1,j-1
                f(i,j) = abs(a(i)-a(j))
                f(j,i) = f(i,j)
            end do
        end do
        status = linalg_status_success
    end subroutine fiedler_complex

    pure subroutine fiedler_integer(a, f, status)
        !! Construct matrices of pairwise absolute differences.
        !! @dimension n = size(a,1)
        !! @require n >= 0
        !! n>=0; matching leading batches may be empty.
        integer, intent(in) :: a(:) !! shape (n); integer input numbers, length n >= 0
        integer, intent(out) :: f(:,:) !! shape (n,n); integer distance matrix
        integer, intent(out) :: status !! success (0), invalid shape (1), or integer distance overflow (4)
        integer :: n, i, j
        logical :: valid

        f = 0
        status = linalg_status_invalid_shape
        n = size(a)
        if (size(f,1) /= n .or. size(f,2) /= n) return
        do j=1,n
            do i=1,j-1
                call integer_distance(a(i),a(j),f(i,j),valid)
                if (.not. valid) then
                    f=0
                    status=linalg_status_no_convergence
                    return
                end if
                f(j,i) = f(i,j)
            end do
        end do
        status = linalg_status_success
    end subroutine fiedler_integer

    pure subroutine integer_distance(a,b,distance,valid)
        !! Form a representable nonnegative distance without overflowing subtraction.
        integer, intent(in) :: a !! first integer value
        integer, intent(in) :: b !! second integer value
        integer, intent(out) :: distance !! absolute difference, or zero when not representable
        logical, intent(out) :: valid !! true when the difference fits the default integer kind

        distance=0
        valid=.false.
        if (a>=b) then
            if (b<0) then
                if (a>huge(a)+b) return
            end if
            distance=a-b
        else
            if (a<0) then
                if (b>huge(b)+a) return
            end if
            distance=b-a
        end if
        valid=.true.
    end subroutine integer_distance

    pure subroutine fiedler_real_batch(a, f, status)
        !! Construct matrices of pairwise absolute differences.
        !! @dimension batch = size(a,1)
        !! @require batch >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! n>=0; matching leading batches may be empty.
        real(dp), intent(in) :: a(:,:) !! shape (batch,n); real batched vectors
        real(dp), intent(out) :: f(:,:,:) !! shape (batch,n,n); distance matrices
        integer, intent(out) :: status !! success (0) or invalid_shape (1)
        integer :: n, k, s

        f = 0.0_dp
        status = linalg_status_invalid_shape
        n = size(a,2)
        if (size(f,1) /= size(a,1) .or. &
            size(f,2) /= n .or. size(f,3) /= n) return
        do k=1,size(a,1)
            call fiedler_real(a(k,:),f(k,:,:),s)
            if (s /= linalg_status_success) then
                f = 0.0_dp
                status = s
                return
            end if
        end do
        status = linalg_status_success
    end subroutine fiedler_real_batch

    pure subroutine fiedler_complex_batch(a, f, status)
        !! Construct matrices of pairwise absolute differences.
        !! @dimension batch = size(a,1)
        !! @require batch >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! n>=0; matching leading batches may be empty.
        complex(dp), intent(in) :: a(:,:) !! shape (batch,n); complex batched vectors
        real(dp), intent(out) :: f(:,:,:) !! shape (batch,n,n); real distance matrices
        integer, intent(out) :: status !! success (0) or invalid_shape (1)
        integer :: n, k, s

        f = 0.0_dp
        status = linalg_status_invalid_shape
        n = size(a,2)
        if (size(f,1) /= size(a,1) .or. &
            size(f,2) /= n .or. size(f,3) /= n) return
        do k=1,size(a,1)
            call fiedler_complex(a(k,:),f(k,:,:),s)
            if (s /= linalg_status_success) then
                f = 0.0_dp
                status = s
                return
            end if
        end do
        status = linalg_status_success
    end subroutine fiedler_complex_batch

    pure subroutine fiedler_integer_batch(a, f, status)
        !! Construct matrices of pairwise absolute differences.
        !! @dimension batch = size(a,1)
        !! @require batch >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! n>=0; matching leading batches may be empty.
        integer, intent(in) :: a(:,:) !! shape (batch,n); integer batched vectors
        integer, intent(out) :: f(:,:,:) !! shape (batch,n,n); integer distance matrices
        integer, intent(out) :: status !! success (0), invalid shape (1), or integer distance overflow (4)
        integer :: n, k, s

        f = 0
        status = linalg_status_invalid_shape
        n = size(a,2)
        if (size(f,1) /= size(a,1) .or. &
            size(f,2) /= n .or. size(f,3) /= n) return
        do k=1,size(a,1)
            call fiedler_integer(a(k,:),f(k,:,:),s)
            if (s /= linalg_status_success) then
                f = 0
                status = s
                return
            end if
        end do
        status = linalg_status_success
    end subroutine fiedler_integer_batch

end module scifort_linalg_fiedler
