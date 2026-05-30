program matrix_prog
    implicit none
    integer, dimension(2,2) :: my_matrix
    integer :: i,j

    do i = 1, 2
        do j = 1,2
            my_matrix(i,j) = i + i + j -2
        end do
    end do
    print*, my_matrix
end program matrix_prog