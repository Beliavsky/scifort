! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_integrals_bridge
    !! Paired real integrals with matching caller-owned output buffers.
    use scifort_kinds, only : dp
    use scifort_exponential_integrals, only : native_sici => sici, native_shichi => shichi
    implicit none
    private
    public :: integrals_sici, integrals_shichi
    public :: integrals_sici_array, integrals_shichi_array
contains

    pure subroutine integrals_sici(x, si, ci)
        !! Evaluate paired sine/cosine integrals.
        real(dp), intent(in) :: x !! extended real argument
        real(dp), intent(out) :: si !! sine integral
        real(dp), intent(out) :: ci !! real cosine integral

        call native_sici(x, si, ci)
    end subroutine integrals_sici

    pure subroutine integrals_sici_array(x, si, ci, status)
        !! Evaluate paired integrals for n=size(x)>=0, including empty inputs.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @when n == 0: both outputs are empty and no arguments are evaluated
        !! Both outputs require shape (n); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (n); evaluation arguments
        real(dp), intent(out) :: si(:) !! shape (n); sine integral
        real(dp), intent(out) :: ci(:) !! shape (n); real cosine integral
        integer, intent(out) :: status !! 0 success; 1 mismatched output lengths

        status = 1
        if (size(si) /= size(x) .or. size(ci) /= size(x)) return
        call native_sici(x, si, ci)
        status = 0
    end subroutine integrals_sici_array

    pure subroutine integrals_shichi(x, shi, chi)
        !! Evaluate paired hyperbolic sine/cosine integrals.
        real(dp), intent(in) :: x !! extended real argument
        real(dp), intent(out) :: shi !! hyperbolic sine integral
        real(dp), intent(out) :: chi !! real hyperbolic cosine integral

        call native_shichi(x, shi, chi)
    end subroutine integrals_shichi

    pure subroutine integrals_shichi_array(x, shi, chi, status)
        !! Evaluate paired integrals for n=size(x)>=0, including empty inputs.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @when n == 0: both outputs are empty and no arguments are evaluated
        !! Both outputs require shape (n); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (n); evaluation arguments
        real(dp), intent(out) :: shi(:) !! shape (n); hyperbolic sine integral
        real(dp), intent(out) :: chi(:) !! shape (n); real hyperbolic cosine integral
        integer, intent(out) :: status !! 0 success; 1 mismatched output lengths

        status = 1
        if (size(shi) /= size(x) .or. size(chi) /= size(x)) return
        call native_shichi(x, shi, chi)
        status = 0
    end subroutine integrals_shichi_array
end module scifort_integrals_bridge
