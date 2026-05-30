program array_prog3
    implicit none
    real, dimension(5) :: v1
    real, dimension(3) :: v2
    integer :: i
    v1 = (/1.1, 1.2, 1.3, 1.4, 1.5/)
    v2 = v1(2:4)
    print*, 'v1 = ', v1
    print*, 'v2 = ', v2
end program array_prog3