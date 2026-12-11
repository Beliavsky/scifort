! SPDX-License-Identifier: MIT
module scifort_subspace_bridge
    use scifort_kinds, only: dp
    use scifort_linalg_subspaces, only: orth,null_space,subspace_angles
    implicit none
    private
    public :: orth_bounded,null_space_bounded,subspace_angles_bounded
    interface orth_bounded
        module procedure orth_real,orth_complex
    end interface
    interface null_space_bounded
        module procedure null_space_real,null_space_complex
    end interface
    interface subspace_angles_bounded
        module procedure subspace_angles_rr,subspace_angles_rc,subspace_angles_cr,subspace_angles_cc
    end interface
contains
    subroutine orth_real(a,q,count,status,rcond,max_sweeps)
        !! 0<=count<=min(m,n); count is the numerical rank.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension k = size(q,2)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); matrix whose column-space basis is required; empty extents permitted
        real(dp), intent(out) :: q(:,:) !! shape (m,k); column-space basis in leading count columns
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        real(dp), allocatable :: values(:,:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(q,2)
        q=0
        count=0
        status=9
        if (size(q,1)/=m) return
        call orth(a,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        if (size(values,1)/=m) return
        count=size(values,2)
        if (k<count) return
        q(:,1:count)=values
        status=0
    end subroutine orth_real
    subroutine orth_complex(a,q,count,status,rcond,max_sweeps)
        !! 0<=count<=min(m,n); count is the numerical rank.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension k = size(q,2)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); matrix whose column-space basis is required; empty extents permitted
        complex(dp), intent(out) :: q(:,:) !! shape (m,k); column-space basis in leading count columns
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        complex(dp), allocatable :: values(:,:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(q,2)
        q=0
        count=0
        status=9
        if (size(q,1)/=m) return
        call orth(a,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        if (size(values,1)/=m) return
        count=size(values,2)
        if (k<count) return
        q(:,1:count)=values
        status=0
    end subroutine orth_complex
    subroutine null_space_real(a,z,count,status,rcond,max_sweeps)
        !! 0<=count<=n; count is the numerical nullity.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension k = size(z,2)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); linear map whose null-space basis is required; empty extents permitted
        real(dp), intent(out) :: z(:,:) !! shape (n,k); null-space basis in leading count columns
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        real(dp), allocatable :: values(:,:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(z,2)
        z=0
        count=0
        status=9
        if (size(z,1)/=n) return
        call null_space(a,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        if (size(values,1)/=n) return
        count=size(values,2)
        if (k<count) return
        z(:,1:count)=values
        status=0
    end subroutine null_space_real
    subroutine null_space_complex(a,z,count,status,rcond,max_sweeps)
        !! 0<=count<=n; count is the numerical nullity.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension k = size(z,2)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); linear map whose null-space basis is required; empty extents permitted
        complex(dp), intent(out) :: z(:,:) !! shape (n,k); null-space basis in leading count columns
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        complex(dp), allocatable :: values(:,:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(z,2)
        z=0
        count=0
        status=9
        if (size(z,1)/=n) return
        call null_space(a,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        if (size(values,1)/=n) return
        count=size(values,2)
        if (k<count) return
        z(:,1:count)=values
        status=0
    end subroutine null_space_complex
    subroutine subspace_angles_rr(a,b,angles,count,status,rcond,max_sweeps)
        !! 0<=count<=min(m,n,p); count is the smaller numerical column-space rank.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension p = size(b,2)
        !! @require p >= 0
        !! @dimension k = size(angles,1)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); first column-space matrix; empty extents permitted
        real(dp), intent(in) :: b(:,:) !! shape (m,p); second column-space matrix
        real(dp), intent(out) :: angles(:) !! shape (k); descending principal angles in radians; leading count entries
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        real(dp), allocatable :: values(:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(angles,1)
        angles=0
        count=0
        status=9
        if (size(b,1)/=m) return
        call subspace_angles(a,b,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        count=size(values,1)
        if (k<count) return
        angles(1:count)=values
        status=0
    end subroutine subspace_angles_rr
    subroutine subspace_angles_rc(a,b,angles,count,status,rcond,max_sweeps)
        !! 0<=count<=min(m,n,p); count is the smaller numerical column-space rank.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension p = size(b,2)
        !! @require p >= 0
        !! @dimension k = size(angles,1)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        real(dp), intent(in) :: a(:,:) !! shape (m,n); first column-space matrix; empty extents permitted
        complex(dp), intent(in) :: b(:,:) !! shape (m,p); second column-space matrix
        real(dp), intent(out) :: angles(:) !! shape (k); descending principal angles in radians; leading count entries
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        real(dp), allocatable :: values(:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(angles,1)
        angles=0
        count=0
        status=9
        if (size(b,1)/=m) return
        call subspace_angles(a,b,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        count=size(values,1)
        if (k<count) return
        angles(1:count)=values
        status=0
    end subroutine subspace_angles_rc
    subroutine subspace_angles_cr(a,b,angles,count,status,rcond,max_sweeps)
        !! 0<=count<=min(m,n,p); count is the smaller numerical column-space rank.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension p = size(b,2)
        !! @require p >= 0
        !! @dimension k = size(angles,1)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); first column-space matrix; empty extents permitted
        real(dp), intent(in) :: b(:,:) !! shape (m,p); second column-space matrix
        real(dp), intent(out) :: angles(:) !! shape (k); descending principal angles in radians; leading count entries
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        real(dp), allocatable :: values(:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(angles,1)
        angles=0
        count=0
        status=9
        if (size(b,1)/=m) return
        call subspace_angles(a,b,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        count=size(values,1)
        if (k<count) return
        angles(1:count)=values
        status=0
    end subroutine subspace_angles_cr
    subroutine subspace_angles_cc(a,b,angles,count,status,rcond,max_sweeps)
        !! 0<=count<=min(m,n,p); count is the smaller numerical column-space rank.
        !! Copy a rank-dependent native allocation into a caller-capacity result.
        !! @dimension m = size(a,1)
        !! @require m >= 0
        !! @dimension n = size(a,2)
        !! @require n >= 0
        !! @dimension p = size(b,2)
        !! @require p >= 0
        !! @dimension k = size(angles,1)
        !! @require k >= 0
        !! On success count entries/columns are valid; spare capacity is zero.
        !! k>=count is required for success. Status 9 reports insufficient capacity,
        !! with count retaining the required extent and result storage zeroed.
        complex(dp), intent(in) :: a(:,:) !! shape (m,n); first column-space matrix; empty extents permitted
        complex(dp), intent(in) :: b(:,:) !! shape (m,p); second column-space matrix
        real(dp), intent(out) :: angles(:) !! shape (k); descending principal angles in radians; leading count entries
        integer, intent(out) :: count !! required/returned extent; zero on native failure
        integer, intent(out) :: status !! native status, or 9 for shape/capacity mismatch
        real(dp), intent(in), optional :: rcond !! nonnegative finite native relative rank cutoff
        integer, intent(in), optional :: max_sweeps !! positive native Jacobi sweep limit
        real(dp), allocatable :: values(:)
        integer :: m,n,k
        m=size(a,1)
        n=size(a,2)
        k=size(angles,1)
        angles=0
        count=0
        status=9
        if (size(b,1)/=m) return
        call subspace_angles(a,b,values,status,rcond,max_sweeps)
        if (status/=0) return
        status=9
        if (.not. allocated(values)) return
        count=size(values,1)
        if (k<count) return
        angles(1:count)=values
        status=0
    end subroutine subspace_angles_cc
end module scifort_subspace_bridge
