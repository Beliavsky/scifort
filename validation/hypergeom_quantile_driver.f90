! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program hypergeom_quantile_driver
    use scifort_kinds, only : dp
    use scifort_hypergeom, only : hypergeom_ppf, hypergeom_isf
    implicit none
    real(dp) :: population, successes, draws, probability, loc
    integer :: io
    do
        read(*,*,iostat=io) population,successes,draws,probability,loc
        if (io /= 0) exit
        print '(2(es26.17e3,1x))',hypergeom_ppf(probability,population,successes,draws,loc), &
            hypergeom_isf(probability,population,successes,draws,loc)
    end do
end program hypergeom_quantile_driver
