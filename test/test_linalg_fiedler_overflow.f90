! SPDX-License-Identifier: MIT
program test_linalg_fiedler_overflow
    use scifort_linalg_fiedler, only: fiedler
    use scifort_linalg, only: linalg_status_success,linalg_status_no_convergence
    implicit none
    integer :: a(2),f(2,2),batch(2,2),out(2,2,2),status,minimum,maximum

    maximum=huge(0)
    minimum=-maximum-1
    a=[-maximum,maximum]
    call fiedler(a,f,status)
    if (status/=linalg_status_no_convergence .or. any(f/=0)) error stop 1
    a=[minimum,0]
    call fiedler(a,f,status)
    if (status/=linalg_status_no_convergence .or. any(f/=0)) error stop 2
    a=[minimum,-1]
    call fiedler(a,f,status)
    if (status/=linalg_status_success) error stop 3
    if (f(1,2)/=maximum .or. f(2,1)/=maximum .or. f(1,1)/=0 .or. f(2,2)/=0) error stop 4
    a=[-1,minimum]
    call fiedler(a,f,status)
    if (status/=linalg_status_success .or. f(1,2)/=maximum .or. f(2,1)/=maximum) error stop 5
    a=[maximum,0]
    call fiedler(a,f,status)
    if (status/=linalg_status_success .or. f(1,2)/=maximum) error stop 6
    a=[minimum,minimum]
    call fiedler(a,f,status)
    if (status/=linalg_status_success .or. any(f/=0)) error stop 7
    batch(1,:)=[minimum,-1]
    batch(2,:)=[minimum,0]
    call fiedler(batch,out,status)
    if (status/=linalg_status_no_convergence .or. any(out/=0)) error stop 8
    print '(a)','PASS test_linalg_fiedler_overflow'
end program
