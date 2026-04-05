subroutine pairsort(x,y)
    integer, intent(inout) :: x, y
    integer :: n
    if (x>y) then
        n = x
        x = y
        y = n
    end if
end subroutine pairsort

program sort
    implicit none
    integer :: a,b
    read*, a, b
    print*, 'a = ', a, 'b = ', b 
    call pairsort(a,b)
    print*, 'a = ', a, 'b = ', b
end program sort