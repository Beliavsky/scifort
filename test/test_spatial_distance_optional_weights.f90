! SPDX-License-Identifier: MIT
! Omitted weights must retain the unweighted metric defaults in checked builds.
program test_spatial_distance_optional_weights
    use scifort_kinds, only : dp
    use scifort_spatial_distance, only : point_distance, pdist, cdist, &
        spatial_distance_success
    implicit none
    real(dp) :: points(3,2), value, weighted(3)
    real(dp), allocatable :: pairs(:), matrix(:,:)
    integer :: status

    points=reshape([0.0_dp,3.0_dp,3.0_dp,0.0_dp,4.0_dp,0.0_dp],[3,2])
    value=point_distance(points(1,:),points(2,:),status=status)
    call require(status==spatial_distance_success,'default point status')
    call require(abs(value-5.0_dp)<1.e-14_dp,'default point value')
    pairs=pdist(points,status=status)
    call require(status==spatial_distance_success,'default pairwise status')
    call require(all(abs(pairs-[5.0_dp,3.0_dp,4.0_dp])<1.e-14_dp), &
        'default pairwise values')
    matrix=cdist(points,points,status=status)
    call require(status==spatial_distance_success,'default cross-distance status')
    call require(all(abs(matrix-reshape([0.0_dp,5.0_dp,3.0_dp,5.0_dp,0.0_dp, &
        4.0_dp,3.0_dp,4.0_dp,0.0_dp],[3,3]))<1.e-14_dp),'default cross-distance values')

    weighted=[sqrt(52.0_dp),6.0_dp,4.0_dp]
    value=point_distance(points(1,:),points(2,:),w=[4.0_dp,1.0_dp],status=status)
    call require(status==spatial_distance_success,'weighted point status')
    call require(abs(value-weighted(1))<1.e-14_dp,'weighted point value')
    pairs=pdist(points,w=[4.0_dp,1.0_dp],status=status)
    call require(status==spatial_distance_success,'weighted pairwise status')
    call require(all(abs(pairs-weighted)<1.e-14_dp),'weighted pairwise values')
    matrix=cdist(points,points,w=[4.0_dp,1.0_dp],status=status)
    call require(status==spatial_distance_success,'weighted cross-distance status')
    call require(all(abs(matrix(1,2:3)-weighted(1:2))<1.e-14_dp), &
        'weighted cross-distance values')
    print *, 'test_spatial_distance_optional_weights: PASS'
contains
    subroutine require(condition,message)
        logical, intent(in) :: condition !! assertion to verify
        character(len=*), intent(in) :: message !! failure description
        if (condition) return
        print *, 'FAIL: ',message
        error stop 1
    end subroutine require
end program test_spatial_distance_optional_weights
