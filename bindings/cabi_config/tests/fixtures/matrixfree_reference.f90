! SPDX-License-Identifier: MIT
program matrixfree_reference
    use scifort_kinds, only: dp
    use iso_fortran_env, only: int64
    use scifort_linalg_interpolative_operator, only: randomized_interp_decomp_operator, &
        randomized_interp_decomp_operator_complex
    use scifort_linalg_interpolative_svd_operator, only: randomized_interpolative_svd_operator
    use scifort_linalg_spectral_norm, only: estimate_spectral_norm, estimate_spectral_norm_diff, &
        estimate_spectral_norm_operator, estimate_spectral_norm_operator_complex, &
        estimate_spectral_norm_diff_operator, estimate_spectral_norm_diff_operator_complex
    use scifort_linalg_estimate_rank, only: estimate_rank, estimate_rank_operator, &
        estimate_rank_operator_complex
    implicit none
    real(dp) :: a(4,5), b(4,5), estimate, err
    complex(dp) :: z(4,5), zb(4,5)
    real(dp), allocatable :: p(:,:), sk(:,:), u(:,:), s(:), v(:,:)
    complex(dp), allocatable :: zp(:,:), zsk(:,:), zu(:,:), zv(:,:)
    integer, allocatable :: idx(:)
    integer :: i,j,k,status,rank
    do j=1,5
        do i=1,4
            a(i,j)=real(i,dp)+real(1+mod(i,2),dp)*real(j,dp)
            z(i,j)=cmplx(a(i,j),.2_dp*real(i*j,dp),dp)
        end do
    end do
    b=.25_dp*a
    zb=.25_dp*z
    call randomized_interp_decomp_operator(4,5,2,forward,adjoint,idx,p,status, &
        seed=17_int64,oversampling=2,skeleton=sk)
    call emit('id_fixed_real',[real(idx,dp),reshape(p,[size(p)]),reshape(sk,[size(sk)])])
    call randomized_interp_decomp_operator_complex(4,5,2,zforward,zadjoint,idx,zp,status, &
        seed=17_int64,oversampling=2,skeleton=zsk)
    call emit('id_fixed_complex',[real(idx,dp),components(zp),components(zsk)])
    call randomized_interp_decomp_operator(4,5,1e-10_dp,forward,adjoint,k,idx,p,status, &
        seed=17_int64,oversampling=2,verification_probes=6,skeleton=sk,estimated_error=err)
    call emit('id_adaptive_real',[real(k,dp),real(idx,dp),reshape(p,[size(p)]),reshape(sk,[size(sk)]),err])
    call randomized_interp_decomp_operator_complex(4,5,1e-10_dp,zforward,zadjoint,k,idx,zp,status, &
        seed=17_int64,oversampling=2,verification_probes=6,skeleton=zsk,estimated_error=err)
    call emit('id_adaptive_complex',[real(k,dp),real(idx,dp),components(zp),components(zsk),err])
    allocate(u(4,2),s(2),v(5,2),zu(4,2),zv(5,2))
    call randomized_interpolative_svd_operator(4,5,2,forward,adjoint,u,s,v,status, &
        seed=17_int64,oversampling=2)
    call emit('svd_fixed_real',[reshape(u,[size(u)]),s,reshape(v,[size(v)])])
    call randomized_interpolative_svd_operator(4,5,2,zforward,zadjoint,zu,s,zv,status, &
        seed=17_int64,oversampling=2)
    call emit('svd_fixed_complex',[components(zu),s,components(zv)])
    call randomized_interpolative_svd_operator(4,5,1e-10_dp,forward,adjoint,k,u,s,v,status, &
        seed=17_int64,oversampling=2,verification_probes=6,estimated_error=err)
    call emit('svd_adaptive_real',[real(k,dp),reshape(u,[size(u)]),s,reshape(v,[size(v)]),err])
    call randomized_interpolative_svd_operator(4,5,1e-10_dp,zforward,zadjoint,k,zu,s,zv,status, &
        seed=17_int64,oversampling=2,verification_probes=6,estimated_error=err)
    call emit('svd_adaptive_complex',[real(k,dp),components(zu),s,components(zv),err])
    call estimate_spectral_norm(a,estimate,status,its=3,seed=17_int64)
    call emit('spectral_dense_real',[estimate])
    call estimate_spectral_norm(z,estimate,status,its=3,seed=17_int64)
    call emit('spectral_dense_complex',[estimate])
    call estimate_spectral_norm_diff(a,b,estimate,status,its=3,seed=17_int64)
    call emit('spectral_diff_dense_real',[estimate])
    call estimate_spectral_norm_diff(z,zb,estimate,status,its=3,seed=17_int64)
    call emit('spectral_diff_dense_complex',[estimate])
    call estimate_spectral_norm_operator(4,5,forward,adjoint,estimate,status,its=3,seed=17_int64)
    call emit('spectral_operator_real',[estimate])
    call estimate_spectral_norm_operator_complex(4,5,zforward,zadjoint,estimate,status,its=3,seed=17_int64)
    call emit('spectral_operator_complex',[estimate])
    call estimate_spectral_norm_diff_operator(4,5,forward,adjoint,bforward,badjoint,estimate,status, &
        its=3,seed=17_int64)
    call emit('spectral_diff_operator_real',[estimate])
    call estimate_spectral_norm_diff_operator_complex(4,5,zforward,zadjoint,zbforward,zbadjoint, &
        estimate,status,its=3,seed=17_int64)
    call emit('spectral_diff_operator_complex',[estimate])
    call estimate_rank(a,1e-10_dp,rank,status,seed=17_int64,oversampling=2)
    call emit('rank_dense_real',[real(rank,dp)])
    call estimate_rank(z,1e-10_dp,rank,status,seed=17_int64,oversampling=2)
    call emit('rank_dense_complex',[real(rank,dp)])
    call estimate_rank_operator(4,5,forward,1e-10_dp,rank,status,seed=17_int64,oversampling=2)
    call emit('rank_operator_real',[real(rank,dp)])
    call estimate_rank_operator_complex(4,5,zforward,1e-10_dp,rank,status,seed=17_int64,oversampling=2)
    call emit('rank_operator_complex',[real(rank,dp)])
contains
    subroutine emit(name,values)
        character(*), intent(in) :: name !! independent native case name
        real(dp), intent(in) :: values(:) !! unrestricted serialized result values
        if (status/=0) error stop 'native reference calculation failed'
        write(*,'(a,*(1x,es25.17))') name,values
    end subroutine emit
    function components(values) result(out)
        !! Serialize each complex column-major element as consecutive real/imaginary components.
        complex(dp), intent(in) :: values(:,:) !! unrestricted complex result matrix
        real(dp) :: out(2*size(values))
        out(1::2)=reshape(real(values,dp),[size(values)])
        out(2::2)=reshape(aimag(values),[size(values)])
    end function components
    subroutine forward(x,y,outcome)
        !! n=5 input elements and m=4 output elements.
        real(dp), intent(in) :: x(:) !! shape (5); input vector
        real(dp), intent(out) :: y(:) !! shape (4); product A*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(a,x)
        outcome=0
    end subroutine forward
    subroutine adjoint(x,y,outcome)
        !! m=4 input elements and n=5 output elements.
        real(dp), intent(in) :: x(:) !! shape (4); input vector
        real(dp), intent(out) :: y(:) !! shape (5); product transpose(A)*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(transpose(a),x)
        outcome=0
    end subroutine adjoint
    subroutine bforward(x,y,outcome)
        !! n=5 input elements and m=4 output elements.
        real(dp), intent(in) :: x(:) !! shape (5); input vector
        real(dp), intent(out) :: y(:) !! shape (4); product B*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(b,x)
        outcome=0
    end subroutine bforward
    subroutine badjoint(x,y,outcome)
        !! m=4 input elements and n=5 output elements.
        real(dp), intent(in) :: x(:) !! shape (4); input vector
        real(dp), intent(out) :: y(:) !! shape (5); product transpose(B)*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(transpose(b),x)
        outcome=0
    end subroutine badjoint
    subroutine zforward(x,y,outcome)
        !! n=5 input elements and m=4 output elements.
        complex(dp), intent(in) :: x(:) !! shape (5); input vector
        complex(dp), intent(out) :: y(:) !! shape (4); product Z*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(z,x)
        outcome=0
    end subroutine zforward
    subroutine zadjoint(x,y,outcome)
        !! m=4 input elements and n=5 output elements.
        complex(dp), intent(in) :: x(:) !! shape (4); input vector
        complex(dp), intent(out) :: y(:) !! shape (5); product adjoint(Z)*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(conjg(transpose(z)),x)
        outcome=0
    end subroutine zadjoint
    subroutine zbforward(x,y,outcome)
        !! n=5 input elements and m=4 output elements.
        complex(dp), intent(in) :: x(:) !! shape (5); input vector
        complex(dp), intent(out) :: y(:) !! shape (4); product ZB*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(zb,x)
        outcome=0
    end subroutine zbforward
    subroutine zbadjoint(x,y,outcome)
        !! m=4 input elements and n=5 output elements.
        complex(dp), intent(in) :: x(:) !! shape (4); input vector
        complex(dp), intent(out) :: y(:) !! shape (5); product adjoint(ZB)*x
        integer, intent(out) :: outcome !! zero on success
        y=matmul(conjg(transpose(zb)),x)
        outcome=0
    end subroutine zbadjoint
end program matrixfree_reference
