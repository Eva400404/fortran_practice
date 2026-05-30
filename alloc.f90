program alloc
    implicit none
    real(8), dimension( : ), allocatable :: my_vec
    integer :: n, ncpts
    print*, 'Enter number of coordinates:'
    read*, ncpts
    allocate(my_vec(ncpts))
    do n = 1, ncpts
        my_vec(n) = acos(-1.0_8) ** n
    end do
    print*, my_vec
end program alloc