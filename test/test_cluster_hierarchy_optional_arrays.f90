! SPDX-License-Identifier: MIT
! Optional inconsistency/monotone arrays preserve absence through convenience calls.
program test_cluster_hierarchy_optional_arrays
    use scifort_kinds, only : dp
    use scifort_cluster_hierarchy, only : linkage, inconsistent, maxdists, &
        fcluster, fclusterdata, fcluster_distance, cluster_success
    implicit none
    real(dp) :: x(5,2)
    real(dp), allocatable :: z(:,:), r(:,:), monocrit(:)
    integer, allocatable :: expected(:), labels(:)
    integer :: status

    x=reshape([0.0_dp,1.2_dp,3.0_dp,6.3_dp,9.0_dp, &
        1.0_dp,0.1_dp,2.0_dp,1.3_dp,3.7_dp],[5,2])
    z=linkage(x,status=status)
    call require(status==cluster_success,'reference linkage')
    r=inconsistent(z,status=status)
    call require(status==cluster_success,'reference inconsistency')
    monocrit=maxdists(z,status=status)
    call require(status==cluster_success,'reference monotone criterion')
    expected=fcluster_distance(z,3.0_dp,status)
    call require(status==cluster_success,'reference distance cut')
    labels=fcluster(z,3,criterion='distance',status=status)
    call require(status==cluster_success.and.all(labels==expected),'absent integer arrays')
    labels=fcluster(z,3,criterion='distance',r=r,status=status)
    call require(status==cluster_success.and.all(labels==expected),'present inconsistency only')
    labels=fcluster(z,3,criterion='distance',monocrit=monocrit,status=status)
    call require(status==cluster_success.and.all(labels==expected),'present monotone only')
    labels=fcluster(z,3,criterion='distance',r=r,monocrit=monocrit,status=status)
    call require(status==cluster_success.and.all(labels==expected),'both arrays present')
    labels=fclusterdata(x,3,criterion='distance',status=status)
    call require(status==cluster_success.and.all(labels==expected),'integer data without arrays')
    labels=fclusterdata(x,3.0_dp,criterion='distance',status=status)
    call require(status==cluster_success.and.all(labels==expected),'real data without arrays')
    labels=fclusterdata(x,3,criterion='distance',r=r,status=status)
    call require(status==cluster_success.and.all(labels==expected),'integer data with array')
    expected=fcluster(z,1.0_dp,r=r,status=status)
    call require(status==cluster_success,'explicit default inconsistency cut')
    labels=fcluster(z,1.0_dp,status=status)
    call require(status==cluster_success.and.all(labels==expected),'implicit real inconsistency')
    labels=fcluster(z,1,status=status)
    call require(status==cluster_success.and.all(labels==expected),'implicit integer inconsistency')
    print *, 'test_cluster_hierarchy_optional_arrays: PASS'
contains
    subroutine require(condition,message)
        logical, intent(in) :: condition !! assertion to verify
        character(len=*), intent(in) :: message !! failure description
        if (condition) return
        print *, 'FAIL: ',message
        error stop 1
    end subroutine require
end program test_cluster_hierarchy_optional_arrays
