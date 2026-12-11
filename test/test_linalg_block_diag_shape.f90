! SPDX-License-Identifier: MIT
program test_linalg_block_diag_shape
    use iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_linalg_block_diag, only: linalg_block,as_block,block_diag_shape
    implicit none
    type(linalg_block) :: empty(0)
    real(dp) :: zero_batch(0,2,2),batch(2,1,1),single(1,2,2)
    integer :: rows,cols,batches,status,kind,rank
    single=1
    batch=2
    call block_diag_shape(empty,3,2,rows,cols,batches,status)
    call check(status==0 .and. rows==1 .and. cols==0 .and. batches==1,'empty list geometry')
    call block_diag_shape([as_block(3.0_dp),as_block([1.0_dp,2.0_dp])],3,2, &
                          rows,cols,batches,status)
    call check(status==0 .and. rows==2 .and. cols==3 .and. batches==1,'scalar and vector rows')
    call block_diag_shape([as_block(single),as_block(batch)],3,3,rows,cols,batches,status)
    call check(status==0 .and. rows==3 .and. cols==3 .and. batches==2,'singleton broadcast')
    call block_diag_shape([as_block(single)],3,2,rows,cols,batches,status)
    call invalid('batched block cannot produce rank two')
    call block_diag_shape([as_block(zero_batch),as_block(1.0_dp)],3,3,rows,cols,batches,status)
    call check(status==0 .and. rows==3 .and. cols==3 .and. batches==0,'zero batch plus scalar')
    call block_diag_shape([as_block(zero_batch),as_block(batch)],3,3,rows,cols,batches,status)
    call invalid('incompatible zero and nonunit batch')
    call block_diag_shape([as_block(1.0_dp)],1,2,rows,cols,batches,status)
    call invalid('real to integer rejected')
    call block_diag_shape([as_block(cmplx(1.0_dp,0.0_dp,dp))],3,2,rows,cols,batches,status)
    call invalid('complex to real rejected even with zero imaginary part')
    call block_diag_shape([as_block(huge(0_int64))],1,2,rows,cols,batches,status)
    call invalid('int64 value outside int32 range')
    do kind=0,5,5
        call block_diag_shape(empty,kind,2,rows,cols,batches,status)
        call invalid('invalid output kind')
    end do
    do rank=1,4,3
        call block_diag_shape(empty,3,rank,rows,cols,batches,status)
        call invalid('invalid output rank')
    end do
    print *, 'Native block-diagonal shape query: PASS'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! assertion predicate
        character(*), intent(in) :: label !! failing assertion description
        if (.not. ok) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine check
    subroutine invalid(label)
        character(*), intent(in) :: label !! rejected geometry or type
        call check(status==1 .and. rows==0 .and. cols==0 .and. batches==0,label)
    end subroutine invalid
end program test_linalg_block_diag_shape
