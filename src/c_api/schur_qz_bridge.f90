! SPDX-License-Identifier: MIT
module scifort_schur_qz_bridge
    use scifort_kinds, only: dp
    use scifort_linalg, only: linalg_status_invalid_shape
    use scifort_linalg_ordqz, only: ordqz_factors
    implicit none
    private
    public :: reorder_real,reorder_complex
    abstract interface
        logical function factor_selector(alpha,beta) result(selected)
            import dp
            implicit none
            complex(dp), intent(in) :: alpha !! homogeneous numerator
            complex(dp), intent(in) :: beta !! homogeneous denominator
        end function
    end interface
contains
    subroutine reorder_real(a_in,b_in,q_in,z_in,aa,bb,q,z,status,sort,sdim,selector)
        !! Reorder caller-supplied factors through independent output copies.
        !! @dimension n = size(a_in,1)
        !! @require n >= 0
        !! Native factor reordering requires 0<=n<=40 and a valid Schur factorization.
        real(dp), intent(in) :: a_in(:,:) !! shape (n,n); original first Schur factor
        real(dp), intent(in) :: b_in(:,:) !! shape (n,n); original second Schur factor
        real(dp), intent(in) :: q_in(:,:) !! shape (n,n); original left Schur basis
        real(dp), intent(in) :: z_in(:,:) !! shape (n,n); original right Schur basis
        real(dp), intent(out) :: aa(:,:) !! shape (n,n); reordered first Schur factor
        real(dp), intent(out) :: bb(:,:) !! shape (n,n); reordered second Schur factor
        real(dp), intent(out) :: q(:,:) !! shape (n,n); reordered left Schur basis
        real(dp), intent(out) :: z(:,:) !! shape (n,n); reordered right Schur basis
        integer, intent(out) :: status !! native status; nonzero invalidates outputs
        character(*), intent(in), optional :: sort !! lhp default; rhp, iuc, ouc or none
        integer, intent(out) :: sdim !! selected eigenvalue count; zero on shape rejection
        procedure(factor_selector), optional :: selector !! absent uses built-in region selection
        integer :: n
        n=size(a_in,1)
        status=linalg_status_invalid_shape
        sdim=0
        if (any(shape(a_in)/=[n,n])) return
        if (any(shape(b_in)/=[n,n])) return
        if (any(shape(q_in)/=[n,n])) return
        if (any(shape(z_in)/=[n,n])) return
        if (any(shape(aa)/=[n,n])) return
        if (any(shape(bb)/=[n,n])) return
        if (any(shape(q)/=[n,n])) return
        if (any(shape(z)/=[n,n])) return
        aa=a_in
        bb=b_in
        q=q_in
        z=z_in
        call ordqz_factors(aa,bb,q,z,status,sort=sort,sdim=sdim,selector=selector)
    end subroutine reorder_real
    subroutine reorder_complex(a_in,b_in,q_in,z_in,aa,bb,q,z,status,sort,sdim,selector)
        !! Reorder caller-supplied factors through independent output copies.
        !! @dimension n = size(a_in,1)
        !! @require n >= 0
        !! Native factor reordering requires 0<=n<=40 and a valid Schur factorization.
        complex(dp), intent(in) :: a_in(:,:) !! shape (n,n); original first Schur factor
        complex(dp), intent(in) :: b_in(:,:) !! shape (n,n); original second Schur factor
        complex(dp), intent(in) :: q_in(:,:) !! shape (n,n); original left Schur basis
        complex(dp), intent(in) :: z_in(:,:) !! shape (n,n); original right Schur basis
        complex(dp), intent(out) :: aa(:,:) !! shape (n,n); reordered first Schur factor
        complex(dp), intent(out) :: bb(:,:) !! shape (n,n); reordered second Schur factor
        complex(dp), intent(out) :: q(:,:) !! shape (n,n); reordered left Schur basis
        complex(dp), intent(out) :: z(:,:) !! shape (n,n); reordered right Schur basis
        integer, intent(out) :: status !! native status; nonzero invalidates outputs
        character(*), intent(in), optional :: sort !! lhp default; rhp, iuc, ouc or none
        integer, intent(out) :: sdim !! selected eigenvalue count; zero on shape rejection
        procedure(factor_selector), optional :: selector !! absent uses built-in region selection
        integer :: n
        n=size(a_in,1)
        status=linalg_status_invalid_shape
        sdim=0
        if (any(shape(a_in)/=[n,n])) return
        if (any(shape(b_in)/=[n,n])) return
        if (any(shape(q_in)/=[n,n])) return
        if (any(shape(z_in)/=[n,n])) return
        if (any(shape(aa)/=[n,n])) return
        if (any(shape(bb)/=[n,n])) return
        if (any(shape(q)/=[n,n])) return
        if (any(shape(z)/=[n,n])) return
        aa=a_in
        bb=b_in
        q=q_in
        z=z_in
        call ordqz_factors(aa,bb,q,z,status,sort=sort,sdim=sdim,selector=selector)
    end subroutine reorder_complex
end module scifort_schur_qz_bridge
