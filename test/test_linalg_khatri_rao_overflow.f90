! SPDX-License-Identifier: MIT
program test_linalg_khatri_rao_overflow
    use iso_fortran_env, only: int32,int64
    use scifort_linalg_khatri_rao, only: khatri_rao
    implicit none
    block
        integer(int32) :: a(2,1)
        integer(int32) :: b(1,1)
        integer(int32) :: c(2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 2/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int32 rank 2/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int32)),'int32/int32 rank 2/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int32)),'int32/int32 rank 2/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 2/2 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int32 rank 2/2 ordinary product')
    end block
    block
        integer(int32) :: a(2,2,1)
        integer(int32) :: b(1,1,1)
        integer(int32) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 3/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int32 rank 3/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int32)),'int32/int32 rank 3/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int32)),'int32/int32 rank 3/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 3/3 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int32 rank 3/3 ordinary product')
    end block
    block
        integer(int32) :: a(2,1)
        integer(int32) :: b(2,1,1)
        integer(int32) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 2/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int32 rank 2/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int32)),'int32/int32 rank 2/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int32)),'int32/int32 rank 2/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 2/3 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int32 rank 2/3 ordinary product')
    end block
    block
        integer(int32) :: a(2,2,1)
        integer(int32) :: b(1,1)
        integer(int32) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 3/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int32 rank 3/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int32)),'int32/int32 rank 3/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int32)),'int32/int32 rank 3/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int32 rank 3/2 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int32 rank 3/2 ordinary product')
    end block
    block
        integer(int32) :: a(2,1)
        integer(int64) :: b(1,1)
        integer(int64) :: c(2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int64 rank 2/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int64 rank 2/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int32/int64 rank 2/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int32/int64 rank 2/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(huge(a),int64)+1), &
            'int32/int64 rank 2/2 widened minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int64 rank 2/2 ordinary product')
    end block
    block
        integer(int32) :: a(2,2,1)
        integer(int64) :: b(1,1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int64 rank 3/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int64 rank 3/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int32/int64 rank 3/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int32/int64 rank 3/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(huge(a),int64)+1), &
            'int32/int64 rank 3/3 widened minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int64 rank 3/3 ordinary product')
    end block
    block
        integer(int32) :: a(2,1)
        integer(int64) :: b(2,1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int64 rank 2/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int64 rank 2/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int32/int64 rank 2/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int32/int64 rank 2/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(huge(a),int64)+1), &
            'int32/int64 rank 2/3 widened minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int64 rank 2/3 ordinary product')
    end block
    block
        integer(int32) :: a(2,2,1)
        integer(int64) :: b(1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int32/int64 rank 3/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int32/int64 rank 3/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int32/int64 rank 3/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int32/int64 rank 3/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(huge(a),int64)+1), &
            'int32/int64 rank 3/2 widened minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int32/int64 rank 3/2 ordinary product')
    end block
    block
        integer(int64) :: a(2,1)
        integer(int32) :: b(1,1)
        integer(int64) :: c(2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 2/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int32 rank 2/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int32 rank 2/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int32 rank 2/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 2/2 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int32 rank 2/2 ordinary product')
    end block
    block
        integer(int64) :: a(2,2,1)
        integer(int32) :: b(1,1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 3/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int32 rank 3/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int32 rank 3/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int32 rank 3/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 3/3 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int32 rank 3/3 ordinary product')
    end block
    block
        integer(int64) :: a(2,1)
        integer(int32) :: b(2,1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 2/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int32 rank 2/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int32 rank 2/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int32 rank 2/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 2/3 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int32 rank 2/3 ordinary product')
    end block
    block
        integer(int64) :: a(2,2,1)
        integer(int32) :: b(1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 3/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int32 rank 3/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int32 rank 3/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int32 rank 3/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int32 rank 3/2 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int32 rank 3/2 ordinary product')
    end block
    block
        integer(int64) :: a(2,1)
        integer(int64) :: b(1,1)
        integer(int64) :: c(2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 2/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int64 rank 2/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int64 rank 2/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int64 rank 2/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 2/2 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int64 rank 2/2 ordinary product')
    end block
    block
        integer(int64) :: a(2,2,1)
        integer(int64) :: b(1,1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 3/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int64 rank 3/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int64 rank 3/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int64 rank 3/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 3/3 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int64 rank 3/3 ordinary product')
    end block
    block
        integer(int64) :: a(2,1)
        integer(int64) :: b(2,1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 2/3 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int64 rank 2/3 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int64 rank 2/3 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int64 rank 2/3 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 2/3 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int64 rank 2/3 ordinary product')
    end block
    block
        integer(int64) :: a(2,2,1)
        integer(int64) :: b(1,1)
        integer(int64) :: c(2,2,1)
        integer :: status
        a=1
        b=huge(b)
        a(2,2,1)=huge(a)
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 3/2 late overflow rollback')
        a=0
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==0),'int64/int64 rank 3/2 zero product')
        a=1
        b=-huge(b)-1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(b)-1,int64)),'int64/int64 rank 3/2 minimum right')
        a=-huge(a)-1
        b=1
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==int(-huge(a)-1,int64)),'int64/int64 rank 3/2 minimum left')
        b=-1
        call khatri_rao(a,b,c,status)
        call check(status==4 .and. all(c==0),'int64/int64 rank 3/2 minimum negation')
        a=1
        b=2
        call khatri_rao(a,b,c,status)
        call check(status==0 .and. all(c==2),'int64/int64 rank 3/2 ordinary product')
    end block
    block
        integer(int64), parameter :: lo=-huge(0_int64)-1_int64, hi=huge(0_int64)
        integer(int64), parameter :: left(*)=[lo,lo,lo,hi,hi,hi,-hi,-hi,-1_int64,-2_int64,0_int64]
        integer(int64), parameter :: right(*)=[-1_int64,1_int64,2_int64,-1_int64,1_int64,2_int64, &
            -1_int64,-2_int64,lo,lo,lo]
        integer, parameter :: expected(*)=[4,0,4,0,0,4,0,4,4,4,0]
        integer(int64) :: a(1,1),b(1,1),c(1,1)
        integer :: i,status
        do i=1,size(left)
            a=left(i)
            b=right(i)
            call khatri_rao(a,b,c,status)
            call check(status==expected(i),'int64 sign quadrant boundary')
            if (status/=0) call check(all(c==0),'int64 failed result zero')
        end do
    end block
    print *, 'Khatri-Rao checked integer products: PASS'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! assertion predicate
        character(*), intent(in) :: label !! failing case description
        if (.not. ok) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine
end program
