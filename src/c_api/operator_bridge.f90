! SPDX-License-Identifier: MIT
module scifort_operator_bridge
    use scifort_kinds, only: dp
    use iso_fortran_env, only: int64
    use scifort_linalg, only: linalg_status_invalid_shape
    use scifort_linalg_interpolative_operator, only: randomized_interp_decomp_operator, &
        randomized_interp_decomp_operator_complex
    use scifort_linalg_interpolative_svd_operator, only: randomized_interpolative_svd_operator
    implicit none
    private
    public :: id_fixed
    interface id_fixed
        module procedure id_fixed_real,id_fixed_complex
    end interface
    public :: id_adaptive
    interface id_adaptive
        module procedure id_adaptive_real,id_adaptive_complex
    end interface
    public :: svd_fixed
    interface svd_fixed
        module procedure svd_fixed_real,svd_fixed_complex
    end interface
    public :: svd_adaptive
    interface svd_adaptive
        module procedure svd_adaptive_real,svd_adaptive_complex
    end interface
    abstract interface
        subroutine operator_real(x,y,status)
            !! Apply a reviewed forward or adjoint linear operator.
            !! For an m-by-n operator: input/output lengths are n/m forward, m/n adjoint.
            import dp
            implicit none
            real(dp), intent(in) :: x(:) !! shape (input_length); borrowed input
            real(dp), intent(out) :: y(:) !! shape (output_length); product buffer
            integer, intent(out) :: status !! zero on success; nonzero aborts estimation
        end subroutine operator_real
        subroutine operator_complex(x,y,status)
            !! Apply a reviewed forward or adjoint linear operator.
            !! For an m-by-n operator: input/output lengths are n/m forward, m/n adjoint.
            import dp
            implicit none
            complex(dp), intent(in) :: x(:) !! shape (input_length); borrowed input
            complex(dp), intent(out) :: y(:) !! shape (output_length); product buffer
            integer, intent(out) :: status !! zero on success; nonzero aborts estimation
        end subroutine operator_complex
    end interface
contains
    recursive subroutine id_fixed_real(m,n,k,matvec,rmatvec,idx,proj,status, &
        seed,oversampling,skeleton)
        !! Copy fixed-rank matrix-free interpolative factors into caller-capacity buffers.
        !! @dimension cols = n
        !! @require cols >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! @dimension rows = m
        !! @require rows >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        integer, intent(in) :: k !! requested rank, 0<=k<=min(m,n)
        procedure(operator_real) :: matvec !! A*x; input length n, output length m
        procedure(operator_real) :: rmatvec !! adjoint(A)*x; input length m, output length n
        integer, intent(out) :: idx(:) !! shape (cols); one-based column permutation
        real(dp), intent(out) :: proj(:,:) !! shape (cap,cols); leading (k,n-k) weights
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        real(dp), intent(out), optional :: skeleton(:,:) !! shape (rows,cap); leading k selected columns
        integer, allocatable :: ni(:)
        real(dp), allocatable :: np(:,:),nb(:,:)
        integer :: cap
        cap=size(proj,1)
        status=9
        idx=0
        proj=0
        if (size(idx)/=n.or.size(proj,2)/=n) return
        if (present(skeleton)) then
            skeleton=0
            if (size(skeleton,1)/=m.or.size(skeleton,2)/=cap) return
        end if
        if (present(skeleton)) then
            call randomized_interp_decomp_operator(m,n,k,matvec,rmatvec,ni,np,status,seed=seed, &
                oversampling=oversampling,skeleton=nb)
        else
            call randomized_interp_decomp_operator(m,n,k,matvec,rmatvec,ni,np,status,seed=seed, &
                oversampling=oversampling)
        end if
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(ni).or..not.allocated(np)) return
        if (size(ni)/=n.or.size(np,1)/=k.or.size(np,2)/=n-k.or.cap<k) return
        if (present(skeleton)) then
            if (.not.allocated(nb)) return
            if (size(nb,1)/=m.or.size(nb,2)/=k) return
            skeleton(:,1:k)=nb
        end if
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine id_fixed_real
    recursive subroutine id_adaptive_real(m,n,eps,matvec,rmatvec,k,idx,proj,status, &
        seed,oversampling,verification_probes,skeleton,estimated_error)
        !! Copy adaptive matrix-free interpolative factors into caller-capacity buffers.
        !! @dimension cols = n
        !! @require cols >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! @dimension rows = m
        !! @require rows >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        real(dp), intent(in) :: eps !! finite relative Frobenius target, 0<=eps<1
        procedure(operator_real) :: matvec !! A*x; input length n, output length m
        procedure(operator_real) :: rmatvec !! adjoint(A)*x; input length m, output length n
        integer, intent(out) :: k !! selected rank; required capacity on status 9
        integer, intent(out) :: idx(:) !! shape (cols); one-based column permutation
        real(dp), intent(out) :: proj(:,:) !! shape (cap,cols); leading (k,n-k) weights
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        integer, intent(in), optional :: verification_probes !! residual probes, >=1; default 16
        real(dp), intent(out), optional :: skeleton(:,:) !! shape (rows,cap); leading k selected columns
        real(dp), intent(out), optional :: estimated_error !! sampled relative Frobenius residual
        integer, allocatable :: ni(:)
        real(dp), allocatable :: np(:,:),nb(:,:)
        integer :: cap
        cap=size(proj,1)
        status=9
        k=0
        idx=0
        proj=0
        if (size(idx)/=n.or.size(proj,2)/=n) return
        if (present(skeleton)) then
            skeleton=0
            if (size(skeleton,1)/=m.or.size(skeleton,2)/=cap) return
        end if
        if (present(skeleton)) then
            call randomized_interp_decomp_operator(m,n,eps,matvec,rmatvec,k,ni,np,status, &
                seed=seed,oversampling=oversampling,verification_probes=verification_probes, &
                estimated_error=estimated_error,skeleton=nb)
        else
            call randomized_interp_decomp_operator(m,n,eps,matvec,rmatvec,k,ni,np,status, &
                seed=seed,oversampling=oversampling,verification_probes=verification_probes, &
                estimated_error=estimated_error)
        end if
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(ni).or..not.allocated(np)) return
        if (size(ni)/=n.or.size(np,1)/=k.or.size(np,2)/=n-k.or.cap<k) return
        if (present(skeleton)) then
            if (.not.allocated(nb)) return
            if (size(nb,1)/=m.or.size(nb,2)/=k) return
            skeleton(:,1:k)=nb
        end if
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine id_adaptive_real
    recursive subroutine svd_fixed_real(m,n,k,matvec,rmatvec,u,s,v,status, &
        seed,oversampling)
        !! Copy fixed-rank matrix-free SVD factors into caller-capacity buffers.
        !! @dimension rows = m
        !! @require rows >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! @dimension cols = n
        !! @require cols >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        integer, intent(in) :: k !! requested rank, 0<=k<=min(m,n)
        procedure(operator_real) :: matvec !! A*x; input length n, output length m
        procedure(operator_real) :: rmatvec !! adjoint(A)*x; input length m, output length n
        real(dp), intent(out) :: u(:,:) !! shape (rows,cap); leading k left vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        real(dp), intent(out) :: v(:,:) !! shape (cols,cap); leading k right vectors, not adjoints
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        real(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: cap
        cap=size(s)
        status=9
        u=0
        s=0
        v=0
        if (size(u,1)/=m.or.size(u,2)/=cap) return
        if (size(v,1)/=n.or.size(v,2)/=cap) return
        status=linalg_status_invalid_shape
        if (m<0.or.n<0.or.k<0.or.k>min(m,n)) return
        allocate(nu(m,k),ns(k),nv(n,k))
        call randomized_interpolative_svd_operator(m,n,k,matvec,rmatvec,nu,ns,nv,status, &
            seed=seed,oversampling=oversampling)
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(nu).or..not.allocated(ns).or..not.allocated(nv)) return
        if (size(nu,1)/=m.or.size(nu,2)/=k.or.size(ns)/=k) return
        if (size(nv,1)/=n.or.size(nv,2)/=k.or.cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine svd_fixed_real
    recursive subroutine svd_adaptive_real(m,n,eps,matvec,rmatvec,k,u,s,v,status, &
        seed,oversampling,verification_probes,estimated_error)
        !! Copy adaptive matrix-free SVD factors into caller-capacity buffers.
        !! @dimension rows = m
        !! @require rows >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! @dimension cols = n
        !! @require cols >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        real(dp), intent(in) :: eps !! finite relative Frobenius target, 0<=eps<1
        procedure(operator_real) :: matvec !! A*x; input length n, output length m
        procedure(operator_real) :: rmatvec !! adjoint(A)*x; input length m, output length n
        integer, intent(out) :: k !! selected rank; required capacity on status 9
        real(dp), intent(out) :: u(:,:) !! shape (rows,cap); leading k left vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        real(dp), intent(out) :: v(:,:) !! shape (cols,cap); leading k right vectors, not adjoints
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        integer, intent(in), optional :: verification_probes !! residual probes, >=1; default 16
        real(dp), intent(out), optional :: estimated_error !! sampled relative Frobenius residual
        real(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: cap
        cap=size(s)
        status=9
        k=0
        u=0
        s=0
        v=0
        if (size(u,1)/=m.or.size(u,2)/=cap) return
        if (size(v,1)/=n.or.size(v,2)/=cap) return
        call randomized_interpolative_svd_operator(m,n,eps,matvec,rmatvec,k,nu,ns,nv,status, &
            seed=seed,oversampling=oversampling,verification_probes=verification_probes, &
            estimated_error=estimated_error)
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(nu).or..not.allocated(ns).or..not.allocated(nv)) return
        if (size(nu,1)/=m.or.size(nu,2)/=k.or.size(ns)/=k) return
        if (size(nv,1)/=n.or.size(nv,2)/=k.or.cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine svd_adaptive_real
    recursive subroutine id_fixed_complex(m,n,k,matvec,rmatvec,idx,proj,status, &
        seed,oversampling,skeleton)
        !! Copy fixed-rank matrix-free interpolative factors into caller-capacity buffers.
        !! @dimension cols = n
        !! @require cols >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! @dimension rows = m
        !! @require rows >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        integer, intent(in) :: k !! requested rank, 0<=k<=min(m,n)
        procedure(operator_complex) :: matvec !! A*x; input length n, output length m
        procedure(operator_complex) :: rmatvec !! adjoint(A)*x; input length m, output length n
        integer, intent(out) :: idx(:) !! shape (cols); one-based column permutation
        complex(dp), intent(out) :: proj(:,:) !! shape (cap,cols); leading (k,n-k) weights
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        complex(dp), intent(out), optional :: skeleton(:,:) !! shape (rows,cap); leading k selected columns
        integer, allocatable :: ni(:)
        complex(dp), allocatable :: np(:,:),nb(:,:)
        integer :: cap
        cap=size(proj,1)
        status=9
        idx=0
        proj=0
        if (size(idx)/=n.or.size(proj,2)/=n) return
        if (present(skeleton)) then
            skeleton=0
            if (size(skeleton,1)/=m.or.size(skeleton,2)/=cap) return
        end if
        if (present(skeleton)) then
            call randomized_interp_decomp_operator_complex(m,n,k,matvec,rmatvec,ni,np,status, &
                seed=seed,oversampling=oversampling,skeleton=nb)
        else
            call randomized_interp_decomp_operator_complex(m,n,k,matvec,rmatvec,ni,np,status, &
                seed=seed,oversampling=oversampling)
        end if
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(ni).or..not.allocated(np)) return
        if (size(ni)/=n.or.size(np,1)/=k.or.size(np,2)/=n-k.or.cap<k) return
        if (present(skeleton)) then
            if (.not.allocated(nb)) return
            if (size(nb,1)/=m.or.size(nb,2)/=k) return
            skeleton(:,1:k)=nb
        end if
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine id_fixed_complex
    recursive subroutine id_adaptive_complex(m,n,eps,matvec,rmatvec,k,idx,proj,status, &
        seed,oversampling,verification_probes,skeleton,estimated_error)
        !! Copy adaptive matrix-free interpolative factors into caller-capacity buffers.
        !! @dimension cols = n
        !! @require cols >= 0
        !! @dimension cap = size(proj,1)
        !! @require cap >= 0
        !! @dimension rows = m
        !! @require rows >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        real(dp), intent(in) :: eps !! finite relative Frobenius target, 0<=eps<1
        procedure(operator_complex) :: matvec !! A*x; input length n, output length m
        procedure(operator_complex) :: rmatvec !! adjoint(A)*x; input length m, output length n
        integer, intent(out) :: k !! selected rank; required capacity on status 9
        integer, intent(out) :: idx(:) !! shape (cols); one-based column permutation
        complex(dp), intent(out) :: proj(:,:) !! shape (cap,cols); leading (k,n-k) weights
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        integer, intent(in), optional :: verification_probes !! residual probes, >=1; default 16
        complex(dp), intent(out), optional :: skeleton(:,:) !! shape (rows,cap); leading k selected columns
        real(dp), intent(out), optional :: estimated_error !! sampled relative Frobenius residual
        integer, allocatable :: ni(:)
        complex(dp), allocatable :: np(:,:),nb(:,:)
        integer :: cap
        cap=size(proj,1)
        status=9
        k=0
        idx=0
        proj=0
        if (size(idx)/=n.or.size(proj,2)/=n) return
        if (present(skeleton)) then
            skeleton=0
            if (size(skeleton,1)/=m.or.size(skeleton,2)/=cap) return
        end if
        if (present(skeleton)) then
            call randomized_interp_decomp_operator_complex(m,n,eps,matvec,rmatvec,k,ni,np, &
                status,seed=seed,oversampling=oversampling, &
                verification_probes=verification_probes,estimated_error=estimated_error, &
                skeleton=nb)
        else
            call randomized_interp_decomp_operator_complex(m,n,eps,matvec,rmatvec,k,ni,np, &
                status,seed=seed,oversampling=oversampling, &
                verification_probes=verification_probes,estimated_error=estimated_error)
        end if
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(ni).or..not.allocated(np)) return
        if (size(ni)/=n.or.size(np,1)/=k.or.size(np,2)/=n-k.or.cap<k) return
        if (present(skeleton)) then
            if (.not.allocated(nb)) return
            if (size(nb,1)/=m.or.size(nb,2)/=k) return
            skeleton(:,1:k)=nb
        end if
        idx=ni
        proj(1:k,1:n-k)=np
        status=0
    end subroutine id_adaptive_complex
    recursive subroutine svd_fixed_complex(m,n,k,matvec,rmatvec,u,s,v,status, &
        seed,oversampling)
        !! Copy fixed-rank matrix-free SVD factors into caller-capacity buffers.
        !! @dimension rows = m
        !! @require rows >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! @dimension cols = n
        !! @require cols >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        integer, intent(in) :: k !! requested rank, 0<=k<=min(m,n)
        procedure(operator_complex) :: matvec !! A*x; input length n, output length m
        procedure(operator_complex) :: rmatvec !! adjoint(A)*x; input length m, output length n
        complex(dp), intent(out) :: u(:,:) !! shape (rows,cap); leading k left vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        complex(dp), intent(out) :: v(:,:) !! shape (cols,cap); leading k right vectors, not adjoints
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        complex(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: cap
        cap=size(s)
        status=9
        u=0
        s=0
        v=0
        if (size(u,1)/=m.or.size(u,2)/=cap) return
        if (size(v,1)/=n.or.size(v,2)/=cap) return
        status=linalg_status_invalid_shape
        if (m<0.or.n<0.or.k<0.or.k>min(m,n)) return
        allocate(nu(m,k),ns(k),nv(n,k))
        call randomized_interpolative_svd_operator(m,n,k,matvec,rmatvec,nu,ns,nv,status, &
            seed=seed,oversampling=oversampling)
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(nu).or..not.allocated(ns).or..not.allocated(nv)) return
        if (size(nu,1)/=m.or.size(nu,2)/=k.or.size(ns)/=k) return
        if (size(nv,1)/=n.or.size(nv,2)/=k.or.cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine svd_fixed_complex
    recursive subroutine svd_adaptive_complex(m,n,eps,matvec,rmatvec,k,u,s,v,status, &
        seed,oversampling,verification_probes,estimated_error)
        !! Copy adaptive matrix-free SVD factors into caller-capacity buffers.
        !! @dimension rows = m
        !! @require rows >= 0
        !! @dimension cap = size(u,2)
        !! @require cap >= 0
        !! @dimension cols = n
        !! @require cols >= 0
        !! cap>=k is required on success; status 9 retains selected k if capacity is insufficient.
        !! Spare capacity is zero. Adaptive residual estimates are sampled, not certified bounds.
        integer, intent(in) :: m !! operator row count, >=0
        integer, intent(in) :: n !! operator column count, >=0
        real(dp), intent(in) :: eps !! finite relative Frobenius target, 0<=eps<1
        procedure(operator_complex) :: matvec !! A*x; input length n, output length m
        procedure(operator_complex) :: rmatvec !! adjoint(A)*x; input length m, output length n
        integer, intent(out) :: k !! selected rank; required capacity on status 9
        complex(dp), intent(out) :: u(:,:) !! shape (rows,cap); leading k left vectors
        real(dp), intent(out) :: s(:) !! shape (cap); leading k descending singular values
        complex(dp), intent(out) :: v(:,:) !! shape (cols,cap); leading k right vectors, not adjoints
        integer, intent(out) :: status !! native result; 9 shape/capacity failure
        integer(int64), intent(in), optional :: seed !! local RNG seed; native default 20261110
        integer, intent(in), optional :: oversampling !! extra sketch rows, >=0; default 8
        integer, intent(in), optional :: verification_probes !! residual probes, >=1; default 16
        real(dp), intent(out), optional :: estimated_error !! sampled relative Frobenius residual
        complex(dp), allocatable :: nu(:,:),nv(:,:)
        real(dp), allocatable :: ns(:)
        integer :: cap
        cap=size(s)
        status=9
        k=0
        u=0
        s=0
        v=0
        if (size(u,1)/=m.or.size(u,2)/=cap) return
        if (size(v,1)/=n.or.size(v,2)/=cap) return
        call randomized_interpolative_svd_operator(m,n,eps,matvec,rmatvec,k,nu,ns,nv,status, &
            seed=seed,oversampling=oversampling,verification_probes=verification_probes, &
            estimated_error=estimated_error)
        if (status/=0) return
        status=9
        if (k<0.or.k>min(m,n)) return
        if (.not.allocated(nu).or..not.allocated(ns).or..not.allocated(nv)) return
        if (size(nu,1)/=m.or.size(nu,2)/=k.or.size(ns)/=k) return
        if (size(nv,1)/=n.or.size(nv,2)/=k.or.cap<k) return
        u(:,1:k)=nu
        s(1:k)=ns
        v(:,1:k)=nv
        status=0
    end subroutine svd_adaptive_complex
end module scifort_operator_bridge
