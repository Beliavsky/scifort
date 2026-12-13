! SPDX-License-Identifier: MIT
! Pattern offsets follow the supplied origins without reflecting the miss pattern.
program test_ndimage_hit_or_miss
    use scifort_ndimage_morphology, only: binary_hit_or_miss_nd
    implicit none
    logical :: x(5), y(5), a(4,5), actual(4,5), expected(4,5)
    logical :: foreground(3,3), background(2,3)
    integer :: status, i, j

    x=[.true.,.true.,.false.,.false.,.true.]
    call binary_hit_or_miss_nd(x,y,status,structure1=[.false.,.true.,.false.], &
        structure2=[.false.,.false.,.true.])
    call check(status==0,'asymmetric background status')
    call check(all(y.eqv.[.false.,.true.,.false.,.false.,.true.]), &
        'asymmetric background samples the next pixel')

    call binary_hit_or_miss_nd(x,y,status,structure1=[.false.,.true.,.false.], &
        structure2=[.true.,.false.])
    call check(status==0,'even background status')
    call check(all(y.eqv.[.true.,.false.,.false.,.false.,.true.]), &
        'even background samples the preceding pixel')

    call binary_hit_or_miss_nd(x,y,status,structure1=[.false.,.true.,.false.], &
        structure2=[.true.,.false.],origin2=[-1])
    call check(status==0 .and. .not.any(y),'shifted background overlaps foreground')
    call binary_hit_or_miss_nd(x,y,status,structure1=[.false.,.true.,.false.])
    call check(status==0,'complement background status')
    call check(all(y.eqv.[.false.,.false.,.false.,.false.,.true.]), &
        'zero exterior satisfies the background pattern')

    do j=1,size(a,2)
        do i=1,size(a,1)
            a(i,j)=modulo(3*i+2*j,5)>=3
        end do
    end do
    foreground=.false.
    foreground(1,2)=.true.
    foreground(2,2)=.true.
    background=.false.
    background(1,1)=.true.
    background(2,3)=.true.
    call reference(a,foreground,background,[0,0],[-1,0],expected)
    call binary_hit_or_miss_nd(a,actual,status,foreground,background,[0,0],[-1,0])
    call check(status==0 .and. all(actual.eqv.expected),'two-dimensional shifted patterns')
    print '(a)', 'test_ndimage_hit_or_miss: PASS'

contains
    pure subroutine reference(image, hit, miss, hit_origin, miss_origin, result)
        !! n1=size(image,1)>=1; n2=size(image,2)>=1.
        !! h_j=size(hit,j)>=1; m_j=size(miss,j)>=1; result matches image.
        logical, intent(in) :: image(:,:) !! shape (n1,n2); finite image with false exterior
        logical, intent(in) :: hit(:,:) !! shape (h1,h2); required foreground offsets
        logical, intent(in) :: miss(:,:) !! shape (m1,m2); required background offsets
        integer, intent(in) :: hit_origin(2) !! foreground origin in source axis order
        integer, intent(in) :: miss_origin(2) !! background origin in source axis order
        logical, intent(out) :: result(:,:) !! shape (n1,n2); independent pattern matches
        integer :: i, j, u, v, p, q

        result=.true.
        do j=1,size(image,2)
            do i=1,size(image,1)
                do v=1,size(hit,2)
                    do u=1,size(hit,1)
                        if (.not.hit(u,v)) cycle
                        p=i+u-1-size(hit,1)/2-hit_origin(1)
                        q=j+v-1-size(hit,2)/2-hit_origin(2)
                        if (p<1 .or. p>size(image,1) .or. q<1 .or. q>size(image,2)) then
                            result(i,j)=.false.
                        else if (.not.image(p,q)) then
                            result(i,j)=.false.
                        end if
                    end do
                end do
                do v=1,size(miss,2)
                    do u=1,size(miss,1)
                        if (.not.miss(u,v)) cycle
                        p=i+u-1-size(miss,1)/2-miss_origin(1)
                        q=j+v-1-size(miss,2)/2-miss_origin(2)
                        if (p<1 .or. p>size(image,1) .or. q<1 .or. q>size(image,2)) cycle
                        if (image(p,q)) result(i,j)=.false.
                    end do
                end do
            end do
        end do
    end subroutine reference

    subroutine check(ok,message)
        logical, intent(in) :: ok !! required assertion condition
        character(len=*), intent(in) :: message !! failing behavior to report

        if (ok) return
        print '(a)', 'FAIL: '//message
        error stop 1
    end subroutine check
end program test_ndimage_hit_or_miss
