! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
!
! Complex(dp) N-dimensional COO arrays (analogous to complex128 SciPy coo_array).
! Indices are one-based; coords(axis, entry) stores the coordinates of
! each entry. Duplicates and explicitly stored zeros are preserved until
! explicitly coalesced or eliminated. The existing two-dimensional COO,
! CSR and CSC interfaces remain unchanged.
! This module is independent of the existing real-valued COO storage.
module scifort_sparse_coo_nd_complex
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_sparse, only : sparse_success, sparse_invalid_input
    use scifort_sparse_coo_nd, only : coo_nd_array, valid_coo_nd
    implicit none
    private

    public :: coo_nd_complex_array, valid_coo_nd_complex, coo_nd_complex_from_triplets
    public :: coo_nd_complex_get
    public :: coo_nd_complex_sum_duplicates, coo_nd_complex_eliminate_zeros, coo_nd_complex_is_canonical
    public :: coo_nd_complex_transpose, coo_nd_complex_reshape, coo_nd_complex_to_dense_flat
    public :: coo_nd_complex_from_dense_flat, coo_nd_complex_from_dense, coo_nd_complex_to_dense
    public :: coo_nd_complex_conjugate, coo_nd_complex_hermitian
    public :: coo_nd_complex_from_real, coo_nd_complex_to_real

    ! The coordinate/data components are public, retaining the real COO layout.
    type :: coo_nd_complex_array
        integer, allocatable :: shape(:)  !! Length ndim; nonnegative extents.
        integer, allocatable :: coords(:,:) !! Shape (ndim,nnz); one-based coordinates.
        complex(dp), allocatable :: data(:) !! Shape (nnz); duplicates/zeros allowed.
    end type coo_nd_complex_array

contains

    pure elemental logical function finite_complex(z) result(ok)
        !! Check that both components of a complex number are finite.
        complex(dp), intent(in) :: z !! Value; both components must be finite.
        ok = ieee_is_finite(real(z,dp)) .and. ieee_is_finite(aimag(z))
    end function finite_complex


    recursive pure logical function valid_coo_nd_complex(a) result(ok)
        !! Check allocated complex COO storage and both finite value components.
        type(coo_nd_complex_array), intent(in) :: a !! Candidate N-dimensional COO array.
        integer :: ax

        ok = .false.
        if (.not. allocated(a%shape)) return
        if (.not. allocated(a%coords)) return
        if (.not. allocated(a%data)) return
        if (size(a%shape) < 1) return
        if (any(a%shape < 0)) return
        if (size(a%data) == huge(0)) return
        if (size(a%coords,1) /= size(a%shape)) return
        if (size(a%coords,2) /= size(a%data)) return
        do ax = 1, size(a%shape)
            if (any(a%coords(ax,:) < 1)) return
            if (any(a%coords(ax,:) > a%shape(ax))) return
        end do
        if (.not. all(finite_complex(a%data))) return
        ok = .true.
    end function valid_coo_nd_complex

    recursive function coo_nd_complex_from_triplets(dims, coordinates, values, status) result(a)
        !! Copy finite coordinates and values, retaining duplicate entries and explicit zeros.
        !! d=size(dims)>=1, n=size(values)>=0; size(coordinates,1)=d, size(coordinates,2)=n.
        integer, intent(in) :: dims(:) !! shape (d); nonnegative axis lengths
        integer, intent(in) :: coordinates(:,:) !! shape (d,n); one-based coordinates within each axis
        complex(dp), intent(in) :: values(:) !! shape (n); finite paired entries; duplicates and zeros retained
        integer, intent(out), optional :: status !! Zero on success, invalid input otherwise.
        type(coo_nd_complex_array) :: a

        if (present(status)) status = sparse_invalid_input
        if (size(dims) < 1) return
        if (any(dims < 0)) return
        if (size(values) == huge(0)) return
        if (size(coordinates,1) /= size(dims)) return
        if (size(coordinates,2) /= size(values)) return
        if (.not. all(finite_complex(values))) return
        block
            integer :: ax
            do ax = 1, size(dims)
                if (any(coordinates(ax,:) < 1)) return
                if (any(coordinates(ax,:) > dims(ax))) return
            end do
        end block
        a%shape = dims
        a%coords = coordinates
        a%data = values
        if (present(status)) status = sparse_success
    end function coo_nd_complex_from_triplets

    recursive complex(dp) function coo_nd_complex_get(a, indices, status) result(value)
        !! Sum stored entries at one coordinate, returning zero for an unstored valid point.
        !! d=size(a%shape)>=1 for valid input; size(indices)=d.
        type(coo_nd_complex_array), intent(in) :: a !! N-dimensional COO input.
        integer, intent(in) :: indices(:) !! shape (d); one-based queried coordinates
        integer, intent(out), optional :: status !! Zero on success.
        integer :: k

        value = 0.0_dp
        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        if (size(indices) /= size(a%shape)) return
        if (any(indices < 1) .or. any(indices > a%shape)) return
        do k = 1, size(a%data)
            if (.not. all(a%coords(:,k) == indices)) cycle
            value = value + a%data(k)
            if (.not. finite_complex(value)) then
                value = 0.0_dp
                return
            end if
        end do
        if (present(status)) status = sparse_success
    end function coo_nd_complex_get

    recursive pure logical function coords_less(coords, i, j) result(less)
        !! Compare two stored coordinate columns lexicographically.
        !! d=size(coords,1)>=0, n=size(coords,2)>=0; compared column indices lie in 1:n.
        integer, intent(in) :: coords(:,:) !! shape (d,n); lexicographic coordinate keys
        integer, intent(in) :: i !! First entry index.
        integer, intent(in) :: j !! Second entry index.
        integer :: ax

        less = .false.
        do ax = 1, size(coords,1)
            if (coords(ax,i) < coords(ax,j)) then
                less = .true.
                return
            end if
            if (coords(ax,i) > coords(ax,j)) return
        end do
    end function coords_less

    recursive pure logical function coo_nd_complex_is_canonical(a) result(ok)
        !! Check validity and strict lexicographic coordinate ordering.
        type(coo_nd_complex_array), intent(in) :: a !! COO array to check.
        integer :: k

        ok = .false.
        if (.not. valid_coo_nd_complex(a)) return
        do k = 2, size(a%data)
            if (.not. coords_less(a%coords,k-1,k)) return
        end do
        ok = .true.
    end function coo_nd_complex_is_canonical

    recursive subroutine coo_nd_complex_sum_duplicates(a, status)
        !! Sort coordinates and sum duplicates transactionally, retaining explicit zeros.
        type(coo_nd_complex_array), intent(inout) :: a !! Array to canonicalize in C-order.
        integer, intent(out), optional :: status !! Zero on success; unchanged on failure.
        integer, allocatable :: index(:), scratch(:), canon_coords(:,:)
        complex(dp), allocatable :: canon_data(:)
        integer :: n, ndim, width, left, mid, right, i, j, k, count_unique

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        n = size(a%data)
        ndim = size(a%shape)
        allocate(index(n),scratch(n),canon_coords(ndim,n),canon_data(n))
        do i = 1, n
            index(i) = i
        end do
        ! Stable, bottom-up mergesort, avoiding worst-case quadratic sorting.
        width = 1
        do while (width < n)
            left = 1
            do while (left <= n)
                mid = left + min(width,n-left+1) - 1
                right = mid + min(width,n-mid)
                i = left
                j = mid+1
                do k = left, right
                    if (i > mid) then
                        scratch(k) = index(j)
                        j = j+1
                    else if (j > right) then
                        scratch(k) = index(i)
                        i = i+1
                    else if (coords_less(a%coords,index(j),index(i))) then
                        scratch(k) = index(j)
                        j = j+1
                    else
                        scratch(k) = index(i)
                        i = i+1
                    end if
                end do
                if (right == n) exit
                left = right+1
            end do
            index = scratch
            if (width >= (n+1)/2) exit
            width = width*2
        end do
        count_unique = 0
        do k = 1, n
            i = index(k)
            if (count_unique > 0) then
                if (all(canon_coords(:,count_unique) == a%coords(:,i))) then
                    canon_data(count_unique) = canon_data(count_unique) + a%data(i)
                    if (.not. finite_complex(canon_data(count_unique))) return
                    cycle
                end if
            end if
            count_unique = count_unique+1
            canon_coords(:,count_unique) = a%coords(:,i)
            canon_data(count_unique) = a%data(i)
        end do
        a%coords = canon_coords(:,1:count_unique)
        a%data = canon_data(1:count_unique)
        if (present(status)) status = sparse_success
    end subroutine coo_nd_complex_sum_duplicates

    recursive subroutine coo_nd_complex_eliminate_zeros(a, status)
        !! Remove stored zero entries without changing the array shape.
        type(coo_nd_complex_array), intent(inout) :: a !! COO array; duplicate positions retained.
        integer, intent(out), optional :: status !! Zero on success.
        logical, allocatable :: keep(:)
        integer, allocatable :: remaining_coords(:,:)
        integer :: k, j, remaining

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        keep = a%data /= 0.0_dp
        remaining = count(keep)
        allocate(remaining_coords(size(a%shape),remaining))
        j = 0
        do k = 1, size(a%data)
            if (.not. keep(k)) cycle
            j = j+1
            remaining_coords(:,j) = a%coords(:,k)
        end do
        a%coords = remaining_coords
        a%data = pack(a%data,keep)
        if (present(status)) status = sparse_success
    end subroutine coo_nd_complex_eliminate_zeros

    recursive function coo_nd_complex_transpose(a, axes, status) result(b)
        !! Permute coordinate axes without coalescing duplicate entries.
        !! d=size(a%shape)>=1; optional axes is a permutation of 1:d, otherwise axis order is reversed.
        type(coo_nd_complex_array), intent(in) :: a !! COO input, of any positive rank.
        integer, intent(in), optional :: axes(:) !! shape (d) when present; one-based output-axis permutation
        integer, intent(out), optional :: status !! Zero on success.
        type(coo_nd_complex_array) :: b
        integer, allocatable :: permutation(:)
        integer :: ax, rank_a

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        rank_a = size(a%shape)
        allocate(permutation(rank_a))
        if (present(axes)) then
            if (size(axes) /= rank_a) return
            permutation = axes
        else
            permutation = [(rank_a+1-ax,ax=1,rank_a)]
        end if
        if (any(permutation < 1) .or. any(permutation > rank_a)) return
        do ax = 1, rank_a
            if (count(permutation == ax) /= 1) return
        end do
        b%shape = a%shape(permutation)
        b%coords = a%coords(permutation,:)
        b%data = a%data
        if (present(status)) status = sparse_success
    end function coo_nd_complex_transpose

    ! Compute total number of cells without overflowing int64. It is valid
    ! to have enormous *sparse* arrays; this bound applies only to flat indices.
    recursive pure subroutine extent_product(dims, total, ok)
        !! Compute a nonnegative shape product with checked signed-int64 multiplication.
        !! d=size(dims)>=1 for a valid shape; zero extents produce zero total.
        integer, intent(in) :: dims(:) !! shape (d); nonnegative candidate axis lengths
        integer(int64), intent(out) :: total !! Total elements, if representable.
        logical, intent(out) :: ok !! Success flag.
        integer :: ax

        total = 0_int64
        ok = .false.
        if (size(dims) < 1) return
        if (any(dims < 0)) return
        if (any(dims == 0)) then
            ok = .true.
            return
        end if
        total = 1_int64
        do ax = 1, size(dims)
            if (total > huge(total)/int(dims(ax),int64)) return
            total = total*int(dims(ax),int64)
        end do
        ok = .true.
    end subroutine extent_product

    recursive pure logical function valid_order(order) result(ok)
        !! Recognize C/Fortran layout spellings in either letter case.
        character(len=1), intent(in) :: order !! Storage order 'C' or 'F'.
        ok = (order == 'C' .or. order == 'c' .or. &
              order == 'F' .or. order == 'f')
    end function valid_order

    recursive pure integer(int64) function flatten_coords(coordinates, dims, order) result(offset)
        !! Compute a zero-based flattened coordinate in the requested layout.
        !! d=size(dims)>=1, p=size(coordinates)>=d; only the coordinate prefix 1:d is used.
        integer, intent(in) :: coordinates(:) !! shape (p); one-based coordinates within the corresponding axis; p>=d
        integer, intent(in) :: dims(:) !! shape (d); positive axis lengths whose product fits int64
        character(len=1), intent(in) :: order !! 'C' or 'F', already validated.
        integer(int64) :: stride
        integer :: ax

        offset = 0_int64
        if (order == 'C' .or. order == 'c') then
            do ax = 1, size(dims)
                offset = offset*int(dims(ax),int64) + int(coordinates(ax)-1,int64)
            end do
        else
            stride = 1_int64
            do ax = 1, size(dims)
                offset = offset + stride*int(coordinates(ax)-1,int64)
                stride = stride*int(dims(ax),int64)
            end do
        end if
    end function flatten_coords

    recursive pure subroutine unflatten_coords(offset, dims, order, coordinates)
        !! Decode a valid flat offset into one-based coordinates.
        !! d=size(dims)>=1, p=size(coordinates)>=d; only the coordinate prefix 1:d is used.
        !! 0<=offset<product(dims); coordinate positions beyond d are unspecified.
        integer(int64), intent(in) :: offset !! Zero-based flattened index.
        integer, intent(in) :: dims(:) !! shape (d); positive axis lengths whose product fits int64
        character(len=1), intent(in) :: order !! 'C' or 'F', already validated.
        integer, intent(out) :: coordinates(:) !! shape (p); one-based coordinates within the corresponding axis; p>=d
        integer(int64) :: work
        integer :: ax

        work = offset
        if (order == 'C' .or. order == 'c') then
            do ax = size(dims),1,-1
                coordinates(ax) = int(mod(work,int(dims(ax),int64)))+1
                work = work/int(dims(ax),int64)
            end do
        else
            do ax = 1,size(dims)
                coordinates(ax) = int(mod(work,int(dims(ax),int64)))+1
                work = work/int(dims(ax),int64)
            end do
        end if
    end subroutine unflatten_coords

    recursive function coo_nd_complex_reshape(a, new_shape, order, status) result(b)
        !! Change dimensions while retaining flattened element positions in C or Fortran order.
        !! r=size(new_shape)>=1; all extents are nonnegative and the int64 element count equals the input count.
        type(coo_nd_complex_array), intent(in) :: a !! COO input, duplicates and zeros retained.
        integer, intent(in) :: new_shape(:) !! shape (r); target axis lengths
        character(len=1), intent(in), optional :: order !! 'C' (default) or 'F'.
        integer, intent(out), optional :: status !! Zero on success.
        type(coo_nd_complex_array) :: b
        integer(int64) :: nold, nnew, offset
        logical :: old_ok, new_ok
        integer :: k
        character(len=1) :: layout

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        layout = 'C'
        if (present(order)) layout = order
        if (.not. valid_order(layout)) return
        call extent_product(a%shape,nold,old_ok)
        call extent_product(new_shape,nnew,new_ok)
        if (.not. old_ok .or. .not. new_ok) return
        if (nold /= nnew) return
        b%shape = new_shape
        allocate(b%coords(size(new_shape),size(a%data)))
        b%data = a%data
        do k = 1, size(a%data)
            offset = flatten_coords(a%coords(:,k),a%shape,layout)
            call unflatten_coords(offset,new_shape,layout,b%coords(:,k))
        end do
        if (present(status)) status = sparse_success
    end function coo_nd_complex_reshape

    recursive function coo_nd_complex_to_dense_flat(a, status, order, max_elements) result(flat)
        !! Sum duplicate entries into a dense flat buffer with an explicit allocation limit.
        type(coo_nd_complex_array), intent(in) :: a !! COO input with possible duplicates.
        integer, intent(out), optional :: status !! Zero on success.
        character(len=1), intent(in), optional :: order !! 'C' default, or 'F'.
        integer(int64), intent(in), optional :: max_elements !! Dense allocation cap; default 10 million.
        complex(dp), allocatable :: flat(:)
        integer(int64) :: total, location, limit
        logical :: ok
        character(len=1) :: layout
        integer :: k

        allocate(flat(0))
        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        layout = 'C'
        if (present(order)) layout = order
        if (.not. valid_order(layout)) return
        limit = 10000000_int64
        if (present(max_elements)) limit = max_elements
        if (limit < 0_int64) return
        call extent_product(a%shape,total,ok)
        if (.not. ok) return
        if (total > min(int(huge(0),int64),limit)) return
        deallocate(flat)
        allocate(flat(int(total)))
        flat = 0.0_dp
        do k = 1, size(a%data)
            location = flatten_coords(a%coords(:,k),a%shape,layout) + 1_int64
            flat(int(location)) = flat(int(location)) + a%data(k)
            if (.not. finite_complex(flat(int(location)))) then
                deallocate(flat)
                allocate(flat(0))
                return
            end if
        end do
        if (present(status)) status = sparse_success
    end function coo_nd_complex_to_dense_flat

    recursive function coo_nd_complex_from_dense_flat(dims, flat, status, order) result(a)
        !! Decode a finite dense flat buffer in the requested order into coordinate storage.
        !! d=size(dims)>=1, n=size(flat)>=0; the checked dimension product equals n.
        integer, intent(in) :: dims(:) !! shape (d); nonnegative target axis lengths
        complex(dp), intent(in) :: flat(:) !! shape (n); finite dense entries in the requested order
        integer, intent(out), optional :: status !! Zero on success.
        character(len=1), intent(in), optional :: order !! 'C' default, or 'F'.
        type(coo_nd_complex_array) :: a
        integer(int64) :: total
        logical :: ok
        integer, allocatable :: coordinates(:,:)
        complex(dp), allocatable :: values(:)
        character(len=1) :: layout
        integer :: k, j, nnz, ierr

        if (present(status)) status = sparse_invalid_input
        layout = 'C'
        if (present(order)) layout = order
        if (.not. valid_order(layout)) return
        call extent_product(dims,total,ok)
        if (.not. ok) return
        if (total /= int(size(flat),int64)) return
        if (size(flat) == huge(0)) return
        if (.not. all(finite_complex(flat))) return
        nnz = count(flat /= 0.0_dp)
        allocate(coordinates(size(dims),nnz),values(nnz))
        j = 0
        do k = 1, size(flat)
            if (flat(k) == 0.0_dp) cycle
            j = j+1
            call unflatten_coords(int(k-1,int64),dims,layout,coordinates(:,j))
            values(j) = flat(k)
        end do
        a = coo_nd_complex_from_triplets(dims,coordinates,values,ierr)
        if (ierr /= sparse_success) return
        if (layout == 'F' .or. layout == 'f') then
            call coo_nd_complex_sum_duplicates(a,ierr)
            if (ierr /= sparse_success) return
        end if
        if (present(status)) status = sparse_success
    end function coo_nd_complex_from_dense_flat

    recursive function coo_nd_complex_from_dense(dense, status) result(a)
        !! Copy nonzero finite dense values into coordinate storage.
        !! Dense input extents are unrestricted; assumed-rank entry points accept ranks 1 through 7.
        complex(dp), intent(in) :: dense(..) !! Dense assumed-rank complex input (ranks 1 through 7).
        integer, intent(out), optional :: status !! Zero on success.
        type(coo_nd_complex_array) :: a
        complex(dp), allocatable :: flat(:)
        integer :: ierr

        if (present(status)) status = sparse_invalid_input
        select rank(dense)
        rank(1)
            flat = reshape(dense,[size(dense)])
        rank(2)
            flat = reshape(dense,[size(dense)])
        rank(3)
            flat = reshape(dense,[size(dense)])
        rank(4)
            flat = reshape(dense,[size(dense)])
        rank(5)
            flat = reshape(dense,[size(dense)])
        rank(6)
            flat = reshape(dense,[size(dense)])
        rank(7)
            flat = reshape(dense,[size(dense)])
        rank default
            return
        end select
        a = coo_nd_complex_from_dense_flat(shape(dense),flat,ierr,'F')
        if (present(status)) status = ierr
    end function coo_nd_complex_from_dense

    recursive subroutine coo_nd_complex_to_dense(a, dense, status)
        !! Expand and sum sparse coordinates into a caller-owned or allocated dense array.
        !! d=size(a%shape) must be in 1:7; every output extent equals the corresponding source extent.
        type(coo_nd_complex_array), intent(in) :: a !! COO array, ranks 1 through 7.
        complex(dp), intent(out) :: dense(..) !! shape (a%shape(1),...,a%shape(d)); preallocated dense output
        integer, intent(out), optional :: status !! Zero on success.
        complex(dp), allocatable :: flat(:)
        integer :: ierr

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        if (rank(dense) /= size(a%shape)) return
        if (any(shape(dense) /= a%shape)) return
        flat = coo_nd_complex_to_dense_flat(a,ierr,'F')
        if (ierr /= sparse_success) return
        select rank(dense)
        rank(1)
            dense = reshape(flat,shape(dense))
        rank(2)
            dense = reshape(flat,shape(dense))
        rank(3)
            dense = reshape(flat,shape(dense))
        rank(4)
            dense = reshape(flat,shape(dense))
        rank(5)
            dense = reshape(flat,shape(dense))
        rank(6)
            dense = reshape(flat,shape(dense))
        rank(7)
            dense = reshape(flat,shape(dense))
        rank default
            return
        end select
        if (present(status)) status = sparse_success
    end subroutine coo_nd_complex_to_dense


    recursive function coo_nd_complex_from_real(a, status) result(b)
        !! Copy real coordinate data into complex storage with zero imaginary components.
        type(coo_nd_array), intent(in) :: a !! Real N-dimensional sparse input.
        integer, intent(out), optional :: status !! Success if real input is valid.
        type(coo_nd_complex_array) :: b

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd(a)) return
        b%shape = a%shape
        b%coords = a%coords
        b%data = cmplx(a%data, 0.0_dp, kind=dp)
        if (present(status)) status = sparse_success
    end function coo_nd_complex_from_real

    recursive function coo_nd_complex_to_real(a, status) result(b)
        !! Copy complex coordinate data into real storage only when all imaginary parts are zero.
        type(coo_nd_complex_array), intent(in) :: a !! Complex COO; imaginary components must be zero.
        integer, intent(out), optional :: status !! Invalid when any imaginary part is nonzero.
        type(coo_nd_array) :: b

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        if (any(aimag(a%data) /= 0.0_dp)) return
        b%shape = a%shape
        b%coords = a%coords
        b%data = real(a%data,dp)
        if (present(status)) status = sparse_success
    end function coo_nd_complex_to_real

    recursive function coo_nd_complex_conjugate(a, status) result(b)
        !! Copy coordinate storage and conjugate every stored value.
        type(coo_nd_complex_array), intent(in) :: a !! Input complex COO array.
        integer, intent(out), optional :: status !! Zero on success.
        type(coo_nd_complex_array) :: b

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        b = a
        b%data = conjg(a%data)
        if (present(status)) status = sparse_success
    end function coo_nd_complex_conjugate

    recursive function coo_nd_complex_hermitian(a, status) result(b)
        !! Conjugate and transpose a rank-two complex coordinate array.
        type(coo_nd_complex_array), intent(in) :: a !! Complex COO, rank two.
        integer, intent(out), optional :: status !! Invalid if input is not rank two.
        type(coo_nd_complex_array) :: b

        if (present(status)) status = sparse_invalid_input
        if (.not. valid_coo_nd_complex(a)) return
        if (size(a%shape) /= 2) return
        b = coo_nd_complex_transpose(a, [2,1])
        b%data = conjg(b%data)
        if (present(status)) status = sparse_success
    end function coo_nd_complex_hermitian

end module scifort_sparse_coo_nd_complex
