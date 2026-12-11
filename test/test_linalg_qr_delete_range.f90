! SPDX-License-Identifier: MIT
program test_linalg_qr_delete_range
    use scifort_kinds, only: dp
    use scifort_linalg_qr_updates, only: qr_delete
    implicit none
    real(dp) :: q(2,2),r(2,2),qn(2,2),rn(2,2),qone(1,1),rone(1,2)
    complex(dp) :: qc(2,2),rc(2,2),qnc(2,2),rnc(2,2)
    integer, parameter :: starts(*)=[huge(0),huge(0)-1,2,1,0,-1]
    integer, parameter :: counts(*)=[huge(0),3,huge(0),huge(0),huge(0),huge(0)]
    character(3) :: which
    integer :: i,direction,status
    q=0
    q(1,1)=1
    q(2,2)=1
    r=0
    r(1,1)=2
    r(1,2)=1
    r(2,2)=3
    qc=cmplx(q,0.0_dp,dp)
    rc=cmplx(r,0.0_dp,dp)
    do direction=1,2
        which='row'
        if (direction==2) which='col'
        do i=1,size(starts)
            call qr_delete(q,r,starts(i),qn,rn,status,p=counts(i),which=which)
            call check(status==1 .and. all(qn==0) .and. all(rn==0),'real out-of-range deletion')
            call qr_delete(qc,rc,starts(i),qnc,rnc,status,p=counts(i),which=which)
            call check(status==1 .and. all(qnc==0) .and. all(rnc==0),'complex out-of-range deletion')
        end do
    end do
    call qr_delete(q,r,2,qone,rone,status,p=1,which='row')
    call check(status==0,'valid last-row deletion')
    call check(maxval(abs(matmul(qone,rone)-reshape([2.0_dp,1.0_dp],[1,2])))<1.0e-13_dp, &
               'valid last-row reconstruction')
    print *, 'QR deletion integer bounds: PASS'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! assertion predicate
        character(*), intent(in) :: label !! failing assertion description
        if (.not. ok) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine check
end program test_linalg_qr_delete_range
