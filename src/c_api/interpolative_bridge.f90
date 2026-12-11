! SPDX-License-Identifier: MIT
module scifort_interpolative_bridge
    use scifort_kinds, only: dp
    use iso_fortran_env, only: int64
    use scifort_linalg_interpolative, only: interp_decomp
    use scifort_linalg_interpolative_random, only: randomized_interp_decomp
    use scifort_linalg_interpolative_svd, only: interpolative_svd
    use scifort_linalg_interpolative_svd_random, only: randomized_interpolative_svd
    implicit none
    private
    public :: interp_decomp_tol
    interface interp_decomp_tol
        module procedure interp_decomp_tol_real
        module procedure interp_decomp_tol_complex
    end interface
    public :: randomized_interp_decomp_tol
    interface randomized_interp_decomp_tol
        module procedure randomized_interp_decomp_tol_real
        module procedure randomized_interp_decomp_tol_complex
    end interface
    public :: interpolative_svd_tol
    interface interpolative_svd_tol
        module procedure interpolative_svd_tol_real
        module procedure interpolative_svd_tol_complex
    end interface
    public :: randomized_interpolative_svd_tol
    interface randomized_interpolative_svd_tol
        module procedure randomized_interpolative_svd_tol_real
        module procedure randomized_interpolative_svd_tol_complex
    end interface
contains
    recursive subroutine interp_decomp_tol_real(a,eps,k,idx,proj,status)
        !! Copy native tolerance-selected interpolative coefficients into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        integer, intent(out) :: idx(:) !! shape (n); one-based permutation, zero on failure
        real(dp), intent(out) :: proj(:,:) !! shape (cap,n); leading (k,n-k) coefficients
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        integer, allocatable :: ni(:)
        real(dp), allocatable :: np(:,:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(proj,1)
        k=0
        status=9
        idx=0
        proj=0
        if (size(idx)/=n .or. size(proj,2)/=n) return
        call interp_decomp(a,eps,k,ni,np,status)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(ni) .or. .not. allocated(np)) return
        if (size(ni)/=n .or. size(np,1)/=k .or. size(np,2)/=n-k) return
        if (cap<k) return
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine interp_decomp_tol_real
    recursive subroutine randomized_interp_decomp_tol_real(a,eps,k,idx,proj,status,seed,oversampling)
        !! Copy native tolerance-selected interpolative coefficients into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        integer, intent(out) :: idx(:) !! shape (n); one-based permutation, zero on failure
        real(dp), intent(out) :: proj(:,:) !! shape (cap,n); leading (k,n-k) coefficients
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        integer(int64), intent(in), optional :: seed !! reproducible local RNG seed; native default when absent
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; native default 8
        integer, allocatable :: ni(:)
        real(dp), allocatable :: np(:,:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(proj,1)
        k=0
        status=9
        idx=0
        proj=0
        if (size(idx)/=n .or. size(proj,2)/=n) return
        call randomized_interp_decomp(a,eps,k,ni,np,status,seed,oversampling)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(ni) .or. .not. allocated(np)) return
        if (size(ni)/=n .or. size(np,1)/=k .or. size(np,2)/=n-k) return
        if (cap<k) return
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine randomized_interp_decomp_tol_real
    recursive subroutine interpolative_svd_tol_real(a,eps,k,u,s,v,status)
        !! Copy native tolerance-selected SVD factors into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        real(dp), intent(out) :: u(:,:) !! shape (m,cap); leading k left singular vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        real(dp), intent(out) :: v(:,:) !! shape (n,cap); leading k right vectors, not their adjoint
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        real(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(s)
        k=0
        status=9
        u=0
        s=0
        v=0
        if (size(u,1)/=m .or. size(u,2)/=cap) return
        if (size(v,1)/=n .or. size(v,2)/=cap) return
        call interpolative_svd(a,eps,k,nu,ns,nv,status)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(nu) .or. .not. allocated(ns) .or. .not. allocated(nv)) return
        if (size(nu,1)/=m .or. size(nu,2)/=k .or. size(ns)/=k) return
        if (size(nv,1)/=n .or. size(nv,2)/=k) return
        if (cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine interpolative_svd_tol_real
    recursive subroutine randomized_interpolative_svd_tol_real(a,eps,k,u,s,v,status,seed,oversampling)
        !! Copy native tolerance-selected SVD factors into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        real(dp), intent(out) :: u(:,:) !! shape (m,cap); leading k left singular vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        real(dp), intent(out) :: v(:,:) !! shape (n,cap); leading k right vectors, not their adjoint
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        integer(int64), intent(in), optional :: seed !! reproducible local RNG seed; native default when absent
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; native default 8
        real(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(s)
        k=0
        status=9
        u=0
        s=0
        v=0
        if (size(u,1)/=m .or. size(u,2)/=cap) return
        if (size(v,1)/=n .or. size(v,2)/=cap) return
        call randomized_interpolative_svd(a,eps,k,nu,ns,nv,status,seed,oversampling)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(nu) .or. .not. allocated(ns) .or. .not. allocated(nv)) return
        if (size(nu,1)/=m .or. size(nu,2)/=k .or. size(ns)/=k) return
        if (size(nv,1)/=n .or. size(nv,2)/=k) return
        if (cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine randomized_interpolative_svd_tol_real
    recursive subroutine interp_decomp_tol_complex(a,eps,k,idx,proj,status)
        !! Copy native tolerance-selected interpolative coefficients into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        integer, intent(out) :: idx(:) !! shape (n); one-based permutation, zero on failure
        complex(dp), intent(out) :: proj(:,:) !! shape (cap,n); leading (k,n-k) coefficients
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        integer, allocatable :: ni(:)
        complex(dp), allocatable :: np(:,:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(proj,1)
        k=0
        status=9
        idx=0
        proj=0
        if (size(idx)/=n .or. size(proj,2)/=n) return
        call interp_decomp(a,eps,k,ni,np,status)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(ni) .or. .not. allocated(np)) return
        if (size(ni)/=n .or. size(np,1)/=k .or. size(np,2)/=n-k) return
        if (cap<k) return
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine interp_decomp_tol_complex
    recursive subroutine randomized_interp_decomp_tol_complex(a,eps,k,idx,proj,status,seed,oversampling)
        !! Copy native tolerance-selected interpolative coefficients into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        integer, intent(out) :: idx(:) !! shape (n); one-based permutation, zero on failure
        complex(dp), intent(out) :: proj(:,:) !! shape (cap,n); leading (k,n-k) coefficients
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        integer(int64), intent(in), optional :: seed !! reproducible local RNG seed; native default when absent
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; native default 8
        integer, allocatable :: ni(:)
        complex(dp), allocatable :: np(:,:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(proj,1)
        k=0
        status=9
        idx=0
        proj=0
        if (size(idx)/=n .or. size(proj,2)/=n) return
        call randomized_interp_decomp(a,eps,k,ni,np,status,seed,oversampling)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(ni) .or. .not. allocated(np)) return
        if (size(ni)/=n .or. size(np,1)/=k .or. size(np,2)/=n-k) return
        if (cap<k) return
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine randomized_interp_decomp_tol_complex
    recursive subroutine interpolative_svd_tol_complex(a,eps,k,u,s,v,status)
        !! Copy native tolerance-selected SVD factors into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        complex(dp), intent(out) :: u(:,:) !! shape (m,cap); leading k left singular vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        complex(dp), intent(out) :: v(:,:) !! shape (n,cap); leading k right vectors, not their adjoint
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        complex(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(s)
        k=0
        status=9
        u=0
        s=0
        v=0
        if (size(u,1)/=m .or. size(u,2)/=cap) return
        if (size(v,1)/=n .or. size(v,2)/=cap) return
        call interpolative_svd(a,eps,k,nu,ns,nv,status)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(nu) .or. .not. allocated(ns) .or. .not. allocated(nv)) return
        if (size(nu,1)/=m .or. size(nu,2)/=k .or. size(ns)/=k) return
        if (size(nv,1)/=n .or. size(nv,2)/=k) return
        if (cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine interpolative_svd_tol_complex
    recursive subroutine randomized_interpolative_svd_tol_complex(a,eps,k,u,s,v,status,seed,oversampling)
        !! Copy native tolerance-selected SVD factors into caller-capacity buffers.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! m,n,cap>=0; selected rank k is in 0..min(m,n) on native success.
        !! Success requires cap>=k; spare capacity is zero. Status 9 retains required k on insufficient capacity.
        !! The native computation is performed once; no repeated rank search or hidden RNG state.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); input matrix; empty extents permitted
        real(dp), intent(in) :: eps !! finite relative Frobenius tolerance, 0 <= eps < 1
        integer, intent(out) :: k !! selected/required rank; zero on native failure
        complex(dp), intent(out) :: u(:,:) !! shape (m,cap); leading k left singular vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        complex(dp), intent(out) :: v(:,:) !! shape (n,cap); leading k right vectors, not their adjoint
        integer, intent(out) :: status !! native status; 9 for shape or insufficient capacity
        integer(int64), intent(in), optional :: seed !! reproducible local RNG seed; native default when absent
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; native default 8
        complex(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: m,n,cap
        m=size(a,1)
        n=size(a,2)
        cap=size(s)
        k=0
        status=9
        u=0
        s=0
        v=0
        if (size(u,1)/=m .or. size(u,2)/=cap) return
        if (size(v,1)/=n .or. size(v,2)/=cap) return
        call randomized_interpolative_svd(a,eps,k,nu,ns,nv,status,seed,oversampling)
        if (status/=0) return
        status=9
        if (k<0 .or. k>min(m,n)) return
        if (.not. allocated(nu) .or. .not. allocated(ns) .or. .not. allocated(nv)) return
        if (size(nu,1)/=m .or. size(nu,2)/=k .or. size(ns)/=k) return
        if (size(nv,1)/=n .or. size(nv,2)/=k) return
        if (cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine randomized_interpolative_svd_tol_complex
end module scifort_interpolative_bridge
