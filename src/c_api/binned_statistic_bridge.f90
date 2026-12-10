! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_binned_statistic_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_binned_statistic, only : binned_statistic, binned_statistic_2d, &
        binned_statistic_dd, binned_statistic_result, binned_statistic_2d_result, &
        binned_statistic_dd_result
    implicit none
    private
    public :: binned_1d, binned_1d_callback
    public :: binned_2d, binned_2d_callback
    public :: binned_dd, binned_dd_callback
    abstract interface
        pure function binned_callback(values) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: values(:) !! bin values; unrestricted length, including empty
            real(dp) :: value
        end function
    end interface
contains

    recursive pure subroutine binned_1d( &
        sample, values, bins, ranges, has_range, &
        input_edges, input_counts, edge_flags, requested_core, requested_edges, &
        statistic_code, statistic, bin_edges, edge_counts, statistic_shape, &
        binnumber, expanded, native_status, status)
        !! Native binning; validate all dimensions and capacities before callback execution.
        !! n_bounds = 2; n_values = n_obs except count; empty observations and series are allowed.
        !! Active input_counts are 2 through n_input_edges; inactive entries are ignored.
        !! Effective counts are explicit edge counts or bins+1; n_core = product(counts-1).
        !! n_output_edges = maxval(counts). Both interior/outlier grids must fit default integer.
        !! n_obs and n_series are below huge(0); DD axes must be all automatic or all explicit.
        !! @dimension n_obs = size(sample,1)
        !! @require n_obs >= 0
        !! @dimension n_dim = size(sample,2)
        !! @require n_dim >= 1
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_series = size(values,2)
        !! @require n_series >= 0
        !! @dimension n_bounds = size(ranges,1)
        !! @require n_bounds >= 2
        !! @dimension n_input_edges = size(input_edges,1)
        !! @require n_input_edges >= 0
        !! @dimension n_core = size(statistic,1)
        !! @require n_core >= 1
        !! @dimension n_output_edges = size(bin_edges,1)
        !! @require n_output_edges >= 2
        real(dp), intent(in) :: sample(:, :) !! shape (n_obs,n_dim); coordinate rows
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_series); value columns; ignored for count
        integer, intent(in) :: bins(:) !! shape (n_dim); automatic bin counts
        real(dp), intent(in) :: ranges(:, :) !! shape (n_bounds,n_dim); lower/upper limits; n_bounds = 2
        integer, intent(in) :: has_range !! 0 infer limits; 1 use ranges
        real(dp), intent(in) :: input_edges(:, :) !! shape (n_input_edges,n_dim); padded explicit edge columns
        integer, intent(in) :: input_counts(:) !! shape (n_dim); active explicit edge counts
        integer, intent(in) :: edge_flags(:) !! shape (n_dim); 0 automatic; 1 explicit edges
        integer, intent(in) :: requested_core !! exact interior-bin product
        integer, intent(in) :: requested_edges !! exact maximum active edge count
        integer, intent(in) :: statistic_code !! 1 mean; 2 std; 3 median; 4 count; 5 sum; 6 min; 7 max
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (n_core,n_series); C-order interior bins by value series
        real(dp), allocatable, intent(out) :: bin_edges(:, :) !! shape (n_output_edges,n_dim); NaN-padded edge columns
        integer, allocatable, intent(out) :: edge_counts(:) !! shape (n_dim); valid edge counts
        integer, allocatable, intent(out) :: statistic_shape(:) !! shape (n_dim); interior bin counts
        integer, allocatable, intent(out) :: binnumber(:) !! shape (n_obs); C-order bin numbers including outliers
        integer, allocatable, intent(out) :: expanded(:, :) !! shape (n_dim,n_obs); per-dimension bin numbers
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_series); native status; empty-bin NaNs are valid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 3 result-shape mismatch
        call bin_batch(1, &
            sample, values, bins, ranges, has_range, &
            input_edges, input_counts, edge_flags, requested_core, requested_edges, &
            statistic_code, statistic, bin_edges, edge_counts, statistic_shape, &
            binnumber, expanded, native_status, status)
    end subroutine binned_1d

    recursive pure subroutine binned_1d_callback( &
        sample, values, bins, ranges, has_range, &
        input_edges, input_counts, edge_flags, requested_core, requested_edges, &
        stat_func, statistic, bin_edges, edge_counts, statistic_shape, &
        binnumber, expanded, native_status, status)
        !! Native binning; validate all dimensions and capacities before callback execution.
        !! n_bounds = 2; n_values = n_obs except count; empty observations and series are allowed.
        !! Active input_counts are 2 through n_input_edges; inactive entries are ignored.
        !! Effective counts are explicit edge counts or bins+1; n_core = product(counts-1).
        !! n_output_edges = maxval(counts). Both interior/outlier grids must fit default integer.
        !! n_obs and n_series are below huge(0); DD axes must be all automatic or all explicit.
        !! @dimension n_obs = size(sample,1)
        !! @require n_obs >= 0
        !! @dimension n_dim = size(sample,2)
        !! @require n_dim >= 1
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_series = size(values,2)
        !! @require n_series >= 0
        !! @dimension n_bounds = size(ranges,1)
        !! @require n_bounds >= 2
        !! @dimension n_input_edges = size(input_edges,1)
        !! @require n_input_edges >= 0
        !! @dimension n_core = size(statistic,1)
        !! @require n_core >= 1
        !! @dimension n_output_edges = size(bin_edges,1)
        !! @require n_output_edges >= 2
        real(dp), intent(in) :: sample(:, :) !! shape (n_obs,n_dim); coordinate rows
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_series); value columns; ignored for count
        integer, intent(in) :: bins(:) !! shape (n_dim); automatic bin counts
        real(dp), intent(in) :: ranges(:, :) !! shape (n_bounds,n_dim); lower/upper limits; n_bounds = 2
        integer, intent(in) :: has_range !! 0 infer limits; 1 use ranges
        real(dp), intent(in) :: input_edges(:, :) !! shape (n_input_edges,n_dim); padded explicit edge columns
        integer, intent(in) :: input_counts(:) !! shape (n_dim); active explicit edge counts
        integer, intent(in) :: edge_flags(:) !! shape (n_dim); 0 automatic; 1 explicit edges
        integer, intent(in) :: requested_core !! exact interior-bin product
        integer, intent(in) :: requested_edges !! exact maximum active edge count
        procedure(binned_callback) :: stat_func !! custom vector statistic
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (n_core,n_series); C-order interior bins by value series
        real(dp), allocatable, intent(out) :: bin_edges(:, :) !! shape (n_output_edges,n_dim); NaN-padded edge columns
        integer, allocatable, intent(out) :: edge_counts(:) !! shape (n_dim); valid edge counts
        integer, allocatable, intent(out) :: statistic_shape(:) !! shape (n_dim); interior bin counts
        integer, allocatable, intent(out) :: binnumber(:) !! shape (n_obs); C-order bin numbers including outliers
        integer, allocatable, intent(out) :: expanded(:, :) !! shape (n_dim,n_obs); per-dimension bin numbers
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_series); native status; empty-bin NaNs are valid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 3 result-shape mismatch
        call bin_batch(1, &
            sample, values, bins, ranges, has_range, &
            input_edges, input_counts, edge_flags, requested_core, requested_edges, &
            0, statistic, bin_edges, edge_counts, statistic_shape, &
            binnumber, expanded, native_status, status, stat_func)
    end subroutine binned_1d_callback

    recursive pure subroutine binned_2d( &
        sample, values, bins, ranges, has_range, &
        input_edges, input_counts, edge_flags, requested_core, requested_edges, &
        statistic_code, statistic, bin_edges, edge_counts, statistic_shape, &
        binnumber, expanded, native_status, status)
        !! Native binning; validate all dimensions and capacities before callback execution.
        !! n_bounds = 2; n_values = n_obs except count; empty observations and series are allowed.
        !! Active input_counts are 2 through n_input_edges; inactive entries are ignored.
        !! Effective counts are explicit edge counts or bins+1; n_core = product(counts-1).
        !! n_output_edges = maxval(counts). Both interior/outlier grids must fit default integer.
        !! n_obs and n_series are below huge(0); DD axes must be all automatic or all explicit.
        !! @dimension n_obs = size(sample,1)
        !! @require n_obs >= 0
        !! @dimension n_dim = size(sample,2)
        !! @require n_dim >= 1
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_series = size(values,2)
        !! @require n_series >= 0
        !! @dimension n_bounds = size(ranges,1)
        !! @require n_bounds >= 2
        !! @dimension n_input_edges = size(input_edges,1)
        !! @require n_input_edges >= 0
        !! @dimension n_core = size(statistic,1)
        !! @require n_core >= 1
        !! @dimension n_output_edges = size(bin_edges,1)
        !! @require n_output_edges >= 2
        real(dp), intent(in) :: sample(:, :) !! shape (n_obs,n_dim); coordinate rows
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_series); value columns; ignored for count
        integer, intent(in) :: bins(:) !! shape (n_dim); automatic bin counts
        real(dp), intent(in) :: ranges(:, :) !! shape (n_bounds,n_dim); lower/upper limits; n_bounds = 2
        integer, intent(in) :: has_range !! 0 infer limits; 1 use ranges
        real(dp), intent(in) :: input_edges(:, :) !! shape (n_input_edges,n_dim); padded explicit edge columns
        integer, intent(in) :: input_counts(:) !! shape (n_dim); active explicit edge counts
        integer, intent(in) :: edge_flags(:) !! shape (n_dim); 0 automatic; 1 explicit edges
        integer, intent(in) :: requested_core !! exact interior-bin product
        integer, intent(in) :: requested_edges !! exact maximum active edge count
        integer, intent(in) :: statistic_code !! 1 mean; 2 std; 3 median; 4 count; 5 sum; 6 min; 7 max
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (n_core,n_series); C-order interior bins by value series
        real(dp), allocatable, intent(out) :: bin_edges(:, :) !! shape (n_output_edges,n_dim); NaN-padded edge columns
        integer, allocatable, intent(out) :: edge_counts(:) !! shape (n_dim); valid edge counts
        integer, allocatable, intent(out) :: statistic_shape(:) !! shape (n_dim); interior bin counts
        integer, allocatable, intent(out) :: binnumber(:) !! shape (n_obs); C-order bin numbers including outliers
        integer, allocatable, intent(out) :: expanded(:, :) !! shape (n_dim,n_obs); per-dimension bin numbers
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_series); native status; empty-bin NaNs are valid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 3 result-shape mismatch
        call bin_batch(2, &
            sample, values, bins, ranges, has_range, &
            input_edges, input_counts, edge_flags, requested_core, requested_edges, &
            statistic_code, statistic, bin_edges, edge_counts, statistic_shape, &
            binnumber, expanded, native_status, status)
    end subroutine binned_2d

    recursive pure subroutine binned_2d_callback( &
        sample, values, bins, ranges, has_range, &
        input_edges, input_counts, edge_flags, requested_core, requested_edges, &
        stat_func, statistic, bin_edges, edge_counts, statistic_shape, &
        binnumber, expanded, native_status, status)
        !! Native binning; validate all dimensions and capacities before callback execution.
        !! n_bounds = 2; n_values = n_obs except count; empty observations and series are allowed.
        !! Active input_counts are 2 through n_input_edges; inactive entries are ignored.
        !! Effective counts are explicit edge counts or bins+1; n_core = product(counts-1).
        !! n_output_edges = maxval(counts). Both interior/outlier grids must fit default integer.
        !! n_obs and n_series are below huge(0); DD axes must be all automatic or all explicit.
        !! @dimension n_obs = size(sample,1)
        !! @require n_obs >= 0
        !! @dimension n_dim = size(sample,2)
        !! @require n_dim >= 1
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_series = size(values,2)
        !! @require n_series >= 0
        !! @dimension n_bounds = size(ranges,1)
        !! @require n_bounds >= 2
        !! @dimension n_input_edges = size(input_edges,1)
        !! @require n_input_edges >= 0
        !! @dimension n_core = size(statistic,1)
        !! @require n_core >= 1
        !! @dimension n_output_edges = size(bin_edges,1)
        !! @require n_output_edges >= 2
        real(dp), intent(in) :: sample(:, :) !! shape (n_obs,n_dim); coordinate rows
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_series); value columns; ignored for count
        integer, intent(in) :: bins(:) !! shape (n_dim); automatic bin counts
        real(dp), intent(in) :: ranges(:, :) !! shape (n_bounds,n_dim); lower/upper limits; n_bounds = 2
        integer, intent(in) :: has_range !! 0 infer limits; 1 use ranges
        real(dp), intent(in) :: input_edges(:, :) !! shape (n_input_edges,n_dim); padded explicit edge columns
        integer, intent(in) :: input_counts(:) !! shape (n_dim); active explicit edge counts
        integer, intent(in) :: edge_flags(:) !! shape (n_dim); 0 automatic; 1 explicit edges
        integer, intent(in) :: requested_core !! exact interior-bin product
        integer, intent(in) :: requested_edges !! exact maximum active edge count
        procedure(binned_callback) :: stat_func !! custom vector statistic
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (n_core,n_series); C-order interior bins by value series
        real(dp), allocatable, intent(out) :: bin_edges(:, :) !! shape (n_output_edges,n_dim); NaN-padded edge columns
        integer, allocatable, intent(out) :: edge_counts(:) !! shape (n_dim); valid edge counts
        integer, allocatable, intent(out) :: statistic_shape(:) !! shape (n_dim); interior bin counts
        integer, allocatable, intent(out) :: binnumber(:) !! shape (n_obs); C-order bin numbers including outliers
        integer, allocatable, intent(out) :: expanded(:, :) !! shape (n_dim,n_obs); per-dimension bin numbers
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_series); native status; empty-bin NaNs are valid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 3 result-shape mismatch
        call bin_batch(2, &
            sample, values, bins, ranges, has_range, &
            input_edges, input_counts, edge_flags, requested_core, requested_edges, &
            0, statistic, bin_edges, edge_counts, statistic_shape, &
            binnumber, expanded, native_status, status, stat_func)
    end subroutine binned_2d_callback

    recursive pure subroutine binned_dd( &
        sample, values, bins, ranges, has_range, &
        input_edges, input_counts, edge_flags, requested_core, requested_edges, &
        statistic_code, statistic, bin_edges, edge_counts, statistic_shape, &
        binnumber, expanded, native_status, status)
        !! Native binning; validate all dimensions and capacities before callback execution.
        !! n_bounds = 2; n_values = n_obs except count; empty observations and series are allowed.
        !! Active input_counts are 2 through n_input_edges; inactive entries are ignored.
        !! Effective counts are explicit edge counts or bins+1; n_core = product(counts-1).
        !! n_output_edges = maxval(counts). Both interior/outlier grids must fit default integer.
        !! n_obs and n_series are below huge(0); DD axes must be all automatic or all explicit.
        !! @dimension n_obs = size(sample,1)
        !! @require n_obs >= 0
        !! @dimension n_dim = size(sample,2)
        !! @require n_dim >= 1
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_series = size(values,2)
        !! @require n_series >= 0
        !! @dimension n_bounds = size(ranges,1)
        !! @require n_bounds >= 2
        !! @dimension n_input_edges = size(input_edges,1)
        !! @require n_input_edges >= 0
        !! @dimension n_core = size(statistic,1)
        !! @require n_core >= 1
        !! @dimension n_output_edges = size(bin_edges,1)
        !! @require n_output_edges >= 2
        real(dp), intent(in) :: sample(:, :) !! shape (n_obs,n_dim); coordinate rows
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_series); value columns; ignored for count
        integer, intent(in) :: bins(:) !! shape (n_dim); automatic bin counts
        real(dp), intent(in) :: ranges(:, :) !! shape (n_bounds,n_dim); lower/upper limits; n_bounds = 2
        integer, intent(in) :: has_range !! 0 infer limits; 1 use ranges
        real(dp), intent(in) :: input_edges(:, :) !! shape (n_input_edges,n_dim); padded explicit edge columns
        integer, intent(in) :: input_counts(:) !! shape (n_dim); active explicit edge counts
        integer, intent(in) :: edge_flags(:) !! shape (n_dim); 0 automatic; 1 explicit edges
        integer, intent(in) :: requested_core !! exact interior-bin product
        integer, intent(in) :: requested_edges !! exact maximum active edge count
        integer, intent(in) :: statistic_code !! 1 mean; 2 std; 3 median; 4 count; 5 sum; 6 min; 7 max
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (n_core,n_series); C-order interior bins by value series
        real(dp), allocatable, intent(out) :: bin_edges(:, :) !! shape (n_output_edges,n_dim); NaN-padded edge columns
        integer, allocatable, intent(out) :: edge_counts(:) !! shape (n_dim); valid edge counts
        integer, allocatable, intent(out) :: statistic_shape(:) !! shape (n_dim); interior bin counts
        integer, allocatable, intent(out) :: binnumber(:) !! shape (n_obs); C-order bin numbers including outliers
        integer, allocatable, intent(out) :: expanded(:, :) !! shape (n_dim,n_obs); per-dimension bin numbers
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_series); native status; empty-bin NaNs are valid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 3 result-shape mismatch
        call bin_batch(3, &
            sample, values, bins, ranges, has_range, &
            input_edges, input_counts, edge_flags, requested_core, requested_edges, &
            statistic_code, statistic, bin_edges, edge_counts, statistic_shape, &
            binnumber, expanded, native_status, status)
    end subroutine binned_dd

    recursive pure subroutine binned_dd_callback( &
        sample, values, bins, ranges, has_range, &
        input_edges, input_counts, edge_flags, requested_core, requested_edges, &
        stat_func, statistic, bin_edges, edge_counts, statistic_shape, &
        binnumber, expanded, native_status, status)
        !! Native binning; validate all dimensions and capacities before callback execution.
        !! n_bounds = 2; n_values = n_obs except count; empty observations and series are allowed.
        !! Active input_counts are 2 through n_input_edges; inactive entries are ignored.
        !! Effective counts are explicit edge counts or bins+1; n_core = product(counts-1).
        !! n_output_edges = maxval(counts). Both interior/outlier grids must fit default integer.
        !! n_obs and n_series are below huge(0); DD axes must be all automatic or all explicit.
        !! @dimension n_obs = size(sample,1)
        !! @require n_obs >= 0
        !! @dimension n_dim = size(sample,2)
        !! @require n_dim >= 1
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_series = size(values,2)
        !! @require n_series >= 0
        !! @dimension n_bounds = size(ranges,1)
        !! @require n_bounds >= 2
        !! @dimension n_input_edges = size(input_edges,1)
        !! @require n_input_edges >= 0
        !! @dimension n_core = size(statistic,1)
        !! @require n_core >= 1
        !! @dimension n_output_edges = size(bin_edges,1)
        !! @require n_output_edges >= 2
        real(dp), intent(in) :: sample(:, :) !! shape (n_obs,n_dim); coordinate rows
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_series); value columns; ignored for count
        integer, intent(in) :: bins(:) !! shape (n_dim); automatic bin counts
        real(dp), intent(in) :: ranges(:, :) !! shape (n_bounds,n_dim); lower/upper limits; n_bounds = 2
        integer, intent(in) :: has_range !! 0 infer limits; 1 use ranges
        real(dp), intent(in) :: input_edges(:, :) !! shape (n_input_edges,n_dim); padded explicit edge columns
        integer, intent(in) :: input_counts(:) !! shape (n_dim); active explicit edge counts
        integer, intent(in) :: edge_flags(:) !! shape (n_dim); 0 automatic; 1 explicit edges
        integer, intent(in) :: requested_core !! exact interior-bin product
        integer, intent(in) :: requested_edges !! exact maximum active edge count
        procedure(binned_callback) :: stat_func !! custom vector statistic
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (n_core,n_series); C-order interior bins by value series
        real(dp), allocatable, intent(out) :: bin_edges(:, :) !! shape (n_output_edges,n_dim); NaN-padded edge columns
        integer, allocatable, intent(out) :: edge_counts(:) !! shape (n_dim); valid edge counts
        integer, allocatable, intent(out) :: statistic_shape(:) !! shape (n_dim); interior bin counts
        integer, allocatable, intent(out) :: binnumber(:) !! shape (n_obs); C-order bin numbers including outliers
        integer, allocatable, intent(out) :: expanded(:, :) !! shape (n_dim,n_obs); per-dimension bin numbers
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_series); native status; empty-bin NaNs are valid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 3 result-shape mismatch
        call bin_batch(3, &
            sample, values, bins, ranges, has_range, &
            input_edges, input_counts, edge_flags, requested_core, requested_edges, &
            0, statistic, bin_edges, edge_counts, statistic_shape, &
            binnumber, expanded, native_status, status, stat_func)
    end subroutine binned_dd_callback

    recursive pure subroutine bin_batch(family, sample, values, bins, ranges, has_range, &
            input_edges, input_counts, edge_flags, requested_core, requested_edges, code, &
            statistic, bin_edges, edge_counts, statistic_shape, binnumber, expanded, &
            native_status, status, stat_func)
        !! n = size(sample,1) >= 0, d = size(sample,2) >= 1, ns = size(values,2) >= 0.
        !! nv = size(values,1) equals n unless code = 4. ne = size(input_edges,1) >= 0.
        !! nr = size(ranges,1) = 2. nc is the interior-bin product; no is max edge count.
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); coordinate rows
        real(dp), intent(in) :: values(:, :) !! shape (nv,ns); value columns
        integer, intent(in) :: family !! 1 one-dimensional; 2 two-dimensional; 3 arbitrary dimension
        integer, intent(in) :: bins(:) !! shape (d); automatic bin counts
        real(dp), intent(in) :: ranges(:, :) !! shape (nr,d); optional lower/upper limits
        integer, intent(in) :: has_range !! 0 infer limits; 1 use ranges
        real(dp), intent(in) :: input_edges(:, :) !! shape (ne,d); padded explicit edge columns
        integer, intent(in) :: input_counts(:) !! shape (d); active explicit edge counts, 2 through ne
        integer, intent(in) :: edge_flags(:) !! shape (d); explicit-edge presence flags, 0 or 1
        integer, intent(in) :: requested_core !! nc; exact interior-bin product, >= 1
        integer, intent(in) :: requested_edges !! no; exact maximum edge count, >= 2
        integer, intent(in) :: code !! 0 callback; 1 mean; 2 std; 3 median; 4 count; 5 sum; 6 min; 7 max
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (nc,ns); C-order bins by series
        real(dp), allocatable, intent(out) :: bin_edges(:, :) !! shape (no,d); padded edge columns
        integer, allocatable, intent(out) :: edge_counts(:) !! shape (d); valid edge counts
        integer, allocatable, intent(out) :: statistic_shape(:) !! shape (d); interior bin counts
        integer, allocatable, intent(out) :: binnumber(:) !! shape (n); flat outlier-grid bin numbers
        integer, allocatable, intent(out) :: expanded(:, :) !! shape (d,n); per-dimension bin numbers
        integer, allocatable, intent(out) :: native_status(:) !! shape (ns); native result statuses
        integer, intent(out) :: status !! 0 success; 1 invalid call; 3 result-shape mismatch
        procedure(binned_callback), optional :: stat_func !! custom vector statistic when code = 0
        integer :: n, d, ns, j, k, nc, no
        integer(int64) :: core_product, grid_product, b
        integer, allocatable :: counts(:)
        real(dp), allocatable :: active_range(:, :), active_values(:)
        character(len=6) :: name
        type(binned_statistic_dd_result) :: r
        status = 1
        n = size(sample,1)
        d = size(sample,2)
        ns = size(values,2)
        if (d < 1 .or. d == huge(0) .or. n == huge(0) .or. ns == huge(0)) return
        if (family < 1 .or. family > 3) return
        if (family == 1 .and. d /= 1) return
        if (family == 2 .and. d /= 2) return
        if (size(bins) /= d .or. size(input_counts) /= d .or. size(edge_flags) /= d) return
        if (size(ranges,1) /= 2 .or. size(ranges,2) /= d) return
        if (size(input_edges,2) /= d) return
        if (has_range /= 0 .and. has_range /= 1) return
        if (any(edge_flags < 0) .or. any(edge_flags > 1)) return
        if (code < 0 .or. code > 7) return
        if (present(stat_func) .neqv. (code == 0)) return
        if (code /= 4 .and. size(values,1) /= n) return
        if (family == 3) then
            if (any(bins < 1)) return
            if (any(edge_flags == 1) .and. any(edge_flags == 0)) return
        end if
        ! Check both interior and outlier grids before allocation or default-integer arithmetic.
        allocate(counts(d))
        core_product = 1_int64
        grid_product = 1_int64
        do k = 1,d
            if (edge_flags(k) == 1) then
                if (input_counts(k) < 2 .or. input_counts(k) > size(input_edges,1)) return
                counts(k) = input_counts(k)
                b = int(counts(k),int64)-1_int64
            else
                b = int(bins(k),int64)
                if (b < 1_int64 .or. b > int(huge(0),int64)-2_int64) return
                counts(k) = bins(k)+1
            end if
            if (grid_product > int(huge(0),int64)/(b+2_int64)) return
            grid_product = grid_product*(b+2_int64)
            if (core_product > int(huge(0),int64)/b) return
            core_product = core_product*b
        end do
        nc = int(core_product)
        no = maxval(counts)
        if (requested_core /= nc .or. requested_edges /= no) return
        if (has_range == 1) allocate(active_range,source=ranges)
        name = statistic_name(code)
        ! With no value series, obtain geometry using count and never invoke a callback.
        do j = 1,max(1,ns)
            if (ns == 0) then
                call run_native(family,sample,bins,active_range,input_edges,input_counts, &
                    edge_flags,'count',r)
            else
                if (code /= 4) active_values = values(:,j)
                call run_native(family,sample,bins,active_range,input_edges,input_counts, &
                    edge_flags,name,r,active_values,stat_func)
            end if
            if (r%status /= 0) return
            status = 3
            if (.not. valid_result(r,n,d,nc,no,counts)) return
            if (j == 1) then
                allocate(statistic(nc,ns),native_status(ns))
                bin_edges = r%bin_edges
                edge_counts = r%edge_counts
                statistic_shape = r%statistic_shape
                binnumber = r%binnumber
                expanded = r%binnumber_expanded
            end if
            if (ns > 0) then
                statistic(:,j) = r%statistic
                native_status(j) = r%status
            end if
            status = 1
        end do
        status = 0
    end subroutine bin_batch

    recursive pure subroutine run_native(family,sample,bins,ranges,input_edges,input_counts, &
            edge_flags,name,r,values,stat_func)
        !! n = size(sample,1) >= 0, d = size(sample,2) >= 1, ne = size(input_edges,1) >= 0.
        !! Geometry and effective grid arithmetic have been checked by bin_batch.
        integer, intent(in) :: family !! 1 one-dimensional; 2 two-dimensional; 3 arbitrary dimension
        real(dp), intent(in) :: sample(:, :) !! shape (n,d); coordinate rows
        integer, intent(in) :: bins(:) !! shape (d); automatic bin counts
        real(dp), intent(in), optional :: ranges(:, :) !! shape (2,d); lower/upper limits
        real(dp), intent(in) :: input_edges(:, :) !! shape (ne,d); padded explicit edges
        integer, intent(in) :: input_counts(:) !! shape (d); valid explicit edge counts
        integer, intent(in) :: edge_flags(:) !! shape (d); explicit-edge presence flags
        character(len=*), intent(in) :: name !! built-in statistic name; ignored when callback present
        type(binned_statistic_dd_result), intent(out) :: r !! uniform staged native result
        real(dp), intent(in), optional :: values(:) !! shape (n); observations; absent for count
        procedure(binned_callback), optional :: stat_func !! custom vector statistic
        real(dp), allocatable :: xe(:), ye(:), active_edges(:, :), one_range(:)
        type(binned_statistic_result) :: one
        type(binned_statistic_2d_result) :: two
        integer :: nx, ny, i, j
        if (edge_flags(1) == 1) xe = input_edges(1:input_counts(1),1)
        select case(family)
        case(1)
            if (present(ranges)) one_range = ranges(:,1)
            one = binned_statistic(sample(:,1),values,statistic=name,bins=bins(1), &
                range=one_range,bin_edges=xe,stat_func=stat_func)
            r%status = one%status
            if (r%status /= 0) return
            r%statistic = one%statistic
            r%statistic_shape = [size(one%statistic)]
            r%edge_counts = [size(one%bin_edges)]
            r%bin_edges = reshape(one%bin_edges,[size(one%bin_edges),1])
            r%binnumber = one%binnumber
            r%binnumber_expanded = reshape(one%binnumber,[1,size(sample,1)])
        case(2)
            if (edge_flags(2) == 1) ye = input_edges(1:input_counts(2),2)
            two = binned_statistic_2d(sample(:,1),sample(:,2),values,statistic=name,bins=bins, &
                range=ranges,x_edges=xe,y_edges=ye,stat_func=stat_func)
            r%status = two%status
            if (r%status /= 0) return
            nx = size(two%statistic,1)
            ny = size(two%statistic,2)
            allocate(r%statistic(nx*ny),r%bin_edges(max(nx,ny)+1,2))
            do i=1,nx
                do j=1,ny
                    r%statistic((i-1)*ny+j) = two%statistic(i,j)
                end do
            end do
            r%statistic_shape = [nx,ny]
            r%edge_counts = [nx+1,ny+1]
            r%bin_edges = quiet_nan(0.0_dp)
            r%bin_edges(1:nx+1,1) = two%x_edge
            r%bin_edges(1:ny+1,2) = two%y_edge
            r%binnumber = two%binnumber
            r%binnumber_expanded = two%binnumber_expanded
        case(3)
            if (all(edge_flags == 1)) active_edges = input_edges
            r = binned_statistic_dd(sample,values,statistic=name,bins=bins,range=ranges, &
                bin_edges=active_edges,edge_counts=input_counts,stat_func=stat_func)
        end select
    end subroutine run_native

    pure function statistic_name(code) result(name)
        integer, intent(in) :: code !! 0 callback; 1 through 7 select built-in statistics
        character(len=6) :: name
        character(len=6), parameter :: names(0:7) = &
            [character(len=6) :: '', 'mean', 'std', 'median', 'count', 'sum', 'min', 'max']
        name = names(code)
    end function statistic_name

    pure logical function valid_result(r,n,d,nc,no,counts) result(valid)
        !! d >= 1, n >= 0, nc >= 1, no >= 2; all capacities were checked before native evaluation.
        type(binned_statistic_dd_result), intent(in) :: r !! native result with expected metadata
        integer, intent(in) :: n !! observation count
        integer, intent(in) :: d !! dimension count
        integer, intent(in) :: nc !! interior-bin product
        integer, intent(in) :: no !! maximum edge count
        integer, intent(in) :: counts(:) !! shape (d); expected edge counts
        valid = .false.
        if (.not. allocated(r%statistic) .or. .not. allocated(r%bin_edges)) return
        if (.not. allocated(r%edge_counts) .or. .not. allocated(r%statistic_shape)) return
        if (.not. allocated(r%binnumber) .or. .not. allocated(r%binnumber_expanded)) return
        if (size(r%statistic) /= nc .or. any(shape(r%bin_edges) /= [no,d])) return
        if (size(r%edge_counts) /= d .or. size(r%statistic_shape) /= d) return
        if (size(r%binnumber) /= n .or. any(shape(r%binnumber_expanded) /= [d,n])) return
        if (any(r%edge_counts /= counts) .or. any(r%statistic_shape /= counts-1)) return
        valid = .true.
    end function valid_result
end module scifort_binned_statistic_bridge
