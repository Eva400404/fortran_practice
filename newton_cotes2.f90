program newton_cotes2
    implicit none
    integer :: n, i
    real :: a, b, h, approx, exact, error, x
    real, dimension (4) :: w

    a = 0
    b = acos(-1.0) / 4.0

    exact = 1.0 - sqrt(2.0) / 2.0
    
    print *, "Exact value = ", exact
    print *, " "

    print *, "Closed Newton-Cotes:"

    do n = 1, 3
        call closed_weights(n, w, h, a, b)

        approx = 0.0
        do i = 0, n
            x = a + i*h
            approx = approx + w(i+1)*f(x)
        end do

        error = abs(exact - approx)
        print*, "n = ", n, " approximation = ", approx, " error = ", error
    end do

    print *, " "
    print *, "Open Newton-Cotes:"
    do n = 1, 3
        call open_weights(n, w, h, a, b)

        approx = 0.0
        do i = 1, n+1
            x = a + i*h
            approx = approx + w(i)*f(x)
        end do

        error = abs(exact - approx)

        print *, "n = ", n, " approximation = ", approx, " error = ", error
    end do

contains
    real function f(x)
        implicit none
        real, intent(in) :: x

        f = sin(x)
    end function f

    subroutine closed_weights(n, w, h, a, b)
        implicit none
        integer, intent(in) :: n
        real, intent(out) :: w(4), h
        real, intent(in) :: a, b

        w = 0.0
        h = (b - a) / n

        if (n == 1) then
            w(1) = h / 2.0
            w(2) = h / 2.0
        
        else if (n == 2) then
            w(1) = h / 3.0
            w(2) = 4.0*h / 3.0
            w(3) = h / 3.0
        
        else if (n == 3) then
            w(1) = 3.0*h / 8.0
            w(2) = 9.0*h / 8.0
            w(3) = 9.0*h / 8.0
            w(4) = 3.0*h / 8.0
        end if 
    end subroutine closed_weights

    subroutine open_weights(n, w, h, a, b)
        implicit none
        integer, intent(in) :: n
        real, intent(out) :: w(4), h
        real, intent(in) :: a, b

        w = 0.0
        h = (b-a) / (n+2)

        if (n == 1) then
            w(1) = 3.0*h/2.0
            w(2) = 3.0*h/2.0

        else if (n == 2) then
            w(1) = 8.0*h/3.0
            w(2) = -4.0*h/3.0
            w(3) = 8.0*h/3.0

        else if (n == 3) then
            w(1) = 55.0*h/24.0
            w(2) = 5.0*h/24.0
            w(3) = 5.0*h/24.0
            w(4) = 55.0*h/24.0
        end if
    end subroutine open_weights

end program newton_cotes2