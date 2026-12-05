! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_qmc_bridge
    !! Reviewed array utilities; points occupy rows, coordinates occupy columns.
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_random, only : rng_state
    use scifort_qmc, only : native_scale => qmc_scale, native_discrepancy => qmc_discrepancy, &
        native_update => qmc_update_discrepancy, native_geometric => qmc_geometric_discrepancy, &
        native_vdc => qmc_van_der_corput, native_cd => qmc_random_cd
    use scifort_qmc_lloyd, only : native_lloyd => qmc_lloyd
    implicit none
    private
    public :: qmc_scale, qmc_discrepancy, qmc_update_discrepancy
    public :: qmc_geometric_discrepancy, qmc_van_der_corput, qmc_random_cd, qmc_lloyd
contains

    subroutine qmc_scale(sample, lower, upper, reverse, scaled, status)
        !! Map between a unit cube and coordinate bounds; endpoints are included.
        !! @dimension n = size(sample,1)
        !! @require n >= 0
        !! @dimension d = size(sample,2)
        !! @require d >= 0
        !! Total sample count must fit default integer; empty extents are permitted.
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); input points
        real(dp), intent(in) :: lower(:) !! shape (d); finite lower coordinate bounds
        real(dp), intent(in) :: upper(:) !! shape (d); finite bounds strictly greater than lower
        logical, intent(in) :: reverse !! map bounds to unit cube when true
        real(dp), intent(out) :: scaled(:, :) !! shape (n,d); transformed points
        integer, intent(out) :: status !! 0 success; 1 shape; 2 parameter; 3 bounds
        status = 1
        if (.not. sample_shape_ok(sample)) return
        call native_scale(sample, lower, upper, scaled, status, reverse)
    end subroutine qmc_scale

    subroutine qmc_discrepancy(sample, method, iterative, value, status)
        !! Evaluate a named discrepancy using native unit-cube checks.
        !! @dimension n = size(sample,1)
        !! @require n >= 0
        !! @dimension d = size(sample,2)
        !! @require d >= 0
        !! n,d >= 1 for evaluation; total count fits default integer.
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); unit-cube points
        integer, intent(in) :: method !! 1 CD; 2 WD; 3 MD; 4 L2-star
        logical, intent(in) :: iterative !! use n+1 denominators for centered-discrepancy updates
        real(dp), intent(out) :: value !! discrepancy, or NaN on error
        integer, intent(out) :: status !! 0 success; 1 count; 2 invalid method/data
        character(len=7), parameter :: methods(4) = [character(len=7) :: 'CD','WD','MD','L2-star']
        value = quiet_nan(0.0_dp)
        status = 1
        if (.not. sample_shape_ok(sample)) return
        status = 2
        if (method < 1 .or. method > 4) return
        if (iterative .and. size(sample,1) == huge(0)) return
        value = native_discrepancy(sample, trim(methods(method)), iterative, status)
    end subroutine qmc_discrepancy

    subroutine qmc_update_discrepancy(x_new, sample, initial_disc, value, status)
        !! Append a point to an iterative centered-discrepancy calculation.
        !! @dimension n = size(sample,1)
        !! @require n >= 0
        !! @dimension d = size(sample,2)
        !! @require d >= 0
        !! Total sample count fits default integer; n must permit n+1.
        real(dp), intent(in) :: x_new(:) !! shape (d); new unit-cube point
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); existing unit-cube points
        real(dp), intent(in) :: initial_disc !! finite centered discrepancy with iterative=true
        real(dp), intent(out) :: value !! discrepancy after appending x_new; NaN on error
        integer, intent(out) :: status !! 0 success; 1 count/shape; 2 data
        value = quiet_nan(0.0_dp)
        status = 1
        if (.not. sample_shape_ok(sample) .or. size(x_new) /= size(sample,2)) return
        status = 2
        if (size(sample,1) == huge(0)) return
        value = native_update(x_new, sample, initial_disc, status)
    end subroutine qmc_update_discrepancy

    subroutine qmc_geometric_discrepancy(sample, method, metric, value, status)
        !! Evaluate minimum positive distance or mean minimum-spanning-tree edge.
        !! @dimension n = size(sample,1)
        !! @require n >= 0
        !! @dimension d = size(sample,2)
        !! @require d >= 0
        !! Evaluation needs n >= 2, d >= 1; total count fits default integer.
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); unit-cube points
        integer, intent(in) :: method !! 1 mindist; 2 mst
        integer, intent(in) :: metric !! 1 euclidean; 2 cityblock
        real(dp), intent(out) :: value !! geometric discrepancy, or NaN on error
        integer, intent(out) :: status !! 0 success; 1 count; 2 method/metric/data
        character(len=7), parameter :: methods(2) = [character(len=7) :: 'mindist','mst']
        character(len=9), parameter :: metrics(2) = [character(len=9) :: 'euclidean','cityblock']
        value = quiet_nan(0.0_dp)
        status = 1
        if (.not. sample_shape_ok(sample)) return
        status = 2
        if (method < 1 .or. method > 2 .or. metric < 1 .or. metric > 2) return
        value = native_geometric(sample, trim(methods(method)), trim(metrics(metric)), status)
    end subroutine qmc_geometric_discrepancy

    subroutine qmc_van_der_corput(base, start_index, scramble, state, sequence, status)
        !! Generate an indexed radical-inverse sequence; no persistent engine is stored.
        !! @dimension n = size(sequence)
        !! @require n >= 0
        !! n > 0 requires start_index+n-1 <= huge(default integer).
        !! An empty request validates scalar parameters/state but consumes no randomness.
        integer, intent(in) :: base !! radix >= 2
        integer, intent(in) :: start_index !! zero-based starting index, >= 0
        logical, intent(in) :: scramble !! apply native independent digit permutations when true
        type(rng_state), intent(inout) :: state !! explicit stream used only for scrambling
        real(dp), intent(out) :: sequence(:) !! shape (n); generated values in [0,1)
        integer, intent(out) :: status !! 0 success; 1 extent; 2 invalid base/index; 4 invalid C state
        integer :: n
        status = 1
        if (size(sequence,kind=int64) > int(huge(0),int64)) return
        n = size(sequence)
        status = 2
        if (base < 2 .or. start_index < 0) return
        if (n > 0) then
            if (start_index > huge(0)-(n-1)) return
        end if
        status = 0
        if (n == 0) return
        call native_vdc(n, base, sequence, status, start_index, scramble, state)
    end subroutine qmc_van_der_corput

    subroutine qmc_random_cd(sample, optimized, state, n_iters, n_nochange, n_accepted, n_performed, status)
        !! Optimize centered discrepancy with explicit caller-owned random proposals.
        !! @dimension n = size(sample,1)
        !! @require n >= 0
        !! @dimension d = size(sample,2)
        !! @require d >= 0
        !! Total count fits default integer. Empty samples consume no randomness.
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); input unit-cube points
        real(dp), intent(out) :: optimized(:, :) !! shape (n,d); optimized copy of sample
        type(rng_state), intent(inout) :: state !! explicit stream advanced by native proposals
        integer, intent(in) :: n_iters !! maximum swap proposals, >= 0
        integer, intent(in) :: n_nochange !! maximum consecutive rejections, >= 0
        integer, intent(out) :: n_accepted !! accepted swaps; zero on validation failure
        integer, intent(out) :: n_performed !! attempted swaps; zero on validation failure
        integer, intent(out) :: status !! 0 success; 1 count; 2 options; 3 bounds; 4 invalid C state
        n_accepted = 0
        n_performed = 0
        status = 1
        if (.not. sample_shape_ok(sample)) return
        if (any(shape(optimized) /= shape(sample))) return
        optimized = sample
        call native_cd(optimized, state, status, n_iters, n_nochange, n_accepted, n_performed)
    end subroutine qmc_random_cd

    subroutine qmc_lloyd(sample, optimized, tol, maxiter, n_iterations, status)
        !! Optimize sites using the existing native Delaunay/Voronoi implementation.
        !! @dimension n = size(sample,1)
        !! @require n >= 0
        !! @dimension d = size(sample,2)
        !! @require d >= 0
        !! Evaluation needs d >= 2, n >= d+1; total count fits default integer.
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); input unit-cube sites
        real(dp), intent(out) :: optimized(:, :) !! shape (n,d); optimized copy of sample
        real(dp), intent(in) :: tol !! finite nonnegative L1-spacing tolerance
        integer, intent(in) :: maxiter !! maximum iterations, >= 0
        integer, intent(out) :: n_iterations !! performed iterations; zero on validation failure
        integer, intent(out) :: status !! 0 success; 1 shape/count; 2 options/data; 3 bounds
        n_iterations = 0
        status = 1
        if (.not. sample_shape_ok(sample) .or. size(sample,1) < 1) return
        if (any(shape(optimized) /= shape(sample))) return
        optimized = sample
        status = 2
        if (int(size(sample,1),int64) < int(size(sample,2),int64)+1_int64) return
        call native_lloyd(optimized, status, tol, maxiter, n_iterations)
    end subroutine qmc_lloyd

    pure function sample_shape_ok(sample) result(ok)
        !! n = size(sample,1), d = size(sample,2); permit empty extents.
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); count must fit default integer
        logical :: ok
        ok = int(size(sample,1),int64)*int(size(sample,2),int64) <= int(huge(0),int64)
    end function sample_shape_ok
end module scifort_qmc_bridge
