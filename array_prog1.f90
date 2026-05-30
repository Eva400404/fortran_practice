program array_prog1
    implicit none
    real(8), dimension(5) :: v1
    integer :: i

    do i = 1,5
        v1(i) = 1.0_8 + i * 0.1_8
    end do

    print*, v1
end program