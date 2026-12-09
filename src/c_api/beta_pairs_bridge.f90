! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_beta_pairs_bridge
    !! Paired beta values/inverses with caller-supplied complementary coordinates.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan, negative_infinity
    use scifort_incomplete_beta, only : incomplete_beta_xy, beta_inverse_xy
    implicit none
    private
    public :: pairs_incomplete_beta_xy, pairs_incomplete_beta_xy_array
    public :: pairs_beta_inverse_xy, pairs_beta_inverse_xy_array
contains

    pure elemental function valid_pair(a, b, u, v) result(valid)
        !! Validate shapes and complementary coordinates before native calls.
        real(dp), intent(in) :: a !! first shape, finite and positive
        real(dp), intent(in) :: b !! second shape, finite and positive
        real(dp), intent(in) :: u !! first coordinate in [0,1]
        real(dp), intent(in) :: v !! complementary coordinate in [0,1]
        logical :: valid

        valid = .false.
        if (.not. ieee_is_finite(a) .or. .not. ieee_is_finite(b)) return
        if (a <= 0.0_dp .or. b <= 0.0_dp) return
        if (.not. ieee_is_finite(u) .or. .not. ieee_is_finite(v)) return
        if (u < 0.0_dp .or. u > 1.0_dp .or. v < 0.0_dp .or. v > 1.0_dp) return
        valid = abs((u + v) - 1.0_dp) <= 4.0_dp * epsilon(1.0_dp)
    end function valid_pair

    pure subroutine pairs_incomplete_beta_xy(a, b, x, y, p, q, logp, logq, status)
        !! Evaluate paired beta probabilities and logs; invalid numeric entries produce NaNs.
        !! x+y must equal one within four binary64 epsilons; retain the smaller coordinate.
        real(dp), intent(in) :: a !! first shape, finite and positive
        real(dp), intent(in) :: b !! second shape, finite and positive
        real(dp), intent(in) :: x !! lower coordinate in [0,1]
        real(dp), intent(in) :: y !! complementary coordinate in [0,1]
        real(dp), intent(out) :: p !! lower regularized beta probability in [0,1]
        real(dp), intent(out) :: q !! upper regularized beta probability in [0,1]
        real(dp), intent(out) :: logp !! logarithm of the lower probability
        real(dp), intent(out) :: logq !! logarithm of the upper probability
        integer, intent(out) :: status !! 0 call completed; numeric errors produce NaNs

        status = 0
        if (.not. valid_pair(a, b, x, y)) then
            p = quiet_nan(a)
            q = quiet_nan(a)
            logp = quiet_nan(a)
            logq = quiet_nan(a)
            return
        end if
        if (x == 0.0_dp) then
            p = 0.0_dp
            q = 1.0_dp
            logp = negative_infinity(a)
            logq = 0.0_dp
        else if (y == 0.0_dp) then
            p = 1.0_dp
            q = 0.0_dp
            logp = 0.0_dp
            logq = negative_infinity(a)
        else
            call incomplete_beta_xy(a, b, x, y, p, q, logp, logq)
        end if
    end subroutine pairs_incomplete_beta_xy

    pure subroutine pairs_incomplete_beta_xy_array(a, b, x, y, p, q, logp, logq, status)
        !! Evaluate paired beta probabilities and logs; invalid numeric entries produce NaNs.
        !! x+y must equal one within four binary64 epsilons; retain the smaller coordinate.
        !! @dimension count = size(a)
        !! @require count >= 0
        !! All arrays have equal length; empty arrays are permitted.
        real(dp), intent(in) :: a(:) !! shape (count); first shape, finite and positive
        real(dp), intent(in) :: b(:) !! shape (count); second shape, finite and positive
        real(dp), intent(in) :: x(:) !! shape (count); lower coordinate in [0,1]
        real(dp), intent(in) :: y(:) !! shape (count); complementary coordinate in [0,1]
        real(dp), intent(out) :: p(:) !! shape (count); lower regularized beta probability in [0,1]
        real(dp), intent(out) :: q(:) !! shape (count); upper regularized beta probability in [0,1]
        real(dp), intent(out) :: logp(:) !! shape (count); logarithm of the lower probability
        real(dp), intent(out) :: logq(:) !! shape (count); logarithm of the upper probability
        integer, intent(out) :: status !! 0 valid call; 1 unequal array lengths
        integer :: i

        status = 1
        if (size(b) /= size(a)) return
        if (size(x) /= size(a)) return
        if (size(y) /= size(a)) return
        if (size(p) /= size(a)) return
        if (size(q) /= size(a)) return
        if (size(logp) /= size(a)) return
        if (size(logq) /= size(a)) return
        do i = 1, size(a)
            call pairs_incomplete_beta_xy(a(i), b(i), x(i), y(i), p(i), q(i), logp(i), logq(i), status)
        end do
        status = 0
    end subroutine pairs_incomplete_beta_xy_array

    pure subroutine pairs_beta_inverse_xy(a, b, p, q, x, y, status)
        !! Invert paired beta probabilities; invalid numeric entries produce NaNs.
        !! p+q must equal one within four binary64 epsilons; retain the smaller probability.
        real(dp), intent(in) :: a !! first shape, finite and positive
        real(dp), intent(in) :: b !! second shape, finite and positive
        real(dp), intent(in) :: p !! lower regularized beta probability in [0,1]
        real(dp), intent(in) :: q !! upper regularized beta probability in [0,1]
        real(dp), intent(out) :: x !! lower coordinate in [0,1]
        real(dp), intent(out) :: y !! complementary coordinate in [0,1]
        integer, intent(out) :: status !! 0 call completed; numeric errors produce NaNs

        status = 0
        if (.not. valid_pair(a, b, p, q)) then
            x = quiet_nan(a)
            y = quiet_nan(a)
            return
        end if
        if (p == 0.0_dp) then
            x = 0.0_dp
            y = 1.0_dp
        else if (q == 0.0_dp) then
            x = 1.0_dp
            y = 0.0_dp
        else
            call beta_inverse_xy(a, b, p, q, x, y)
        end if
    end subroutine pairs_beta_inverse_xy

    pure subroutine pairs_beta_inverse_xy_array(a, b, p, q, x, y, status)
        !! Invert paired beta probabilities; invalid numeric entries produce NaNs.
        !! p+q must equal one within four binary64 epsilons; retain the smaller probability.
        !! @dimension count = size(a)
        !! @require count >= 0
        !! All arrays have equal length; empty arrays are permitted.
        real(dp), intent(in) :: a(:) !! shape (count); first shape, finite and positive
        real(dp), intent(in) :: b(:) !! shape (count); second shape, finite and positive
        real(dp), intent(in) :: p(:) !! shape (count); lower regularized beta probability in [0,1]
        real(dp), intent(in) :: q(:) !! shape (count); upper regularized beta probability in [0,1]
        real(dp), intent(out) :: x(:) !! shape (count); lower coordinate in [0,1]
        real(dp), intent(out) :: y(:) !! shape (count); complementary coordinate in [0,1]
        integer, intent(out) :: status !! 0 valid call; 1 unequal array lengths
        integer :: i

        status = 1
        if (size(b) /= size(a)) return
        if (size(p) /= size(a)) return
        if (size(q) /= size(a)) return
        if (size(x) /= size(a)) return
        if (size(y) /= size(a)) return
        do i = 1, size(a)
            call pairs_beta_inverse_xy(a(i), b(i), p(i), q(i), x(i), y(i), status)
        end do
        status = 0
    end subroutine pairs_beta_inverse_xy_array

end module scifort_beta_pairs_bridge
