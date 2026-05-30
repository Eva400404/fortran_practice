program test_gauleg
    implicit none

    integer, parameter :: n = 3
    double precision :: x(n), w(n)
    double precision :: integral
    integer :: i

    call gauleg(-1.d0, 1.d0, x, w, n)

    print *, "Gaussian points and weights:"
    do i = 1, n
        print *, i, x(i), w(i)
    end do

    integral = 0.d0
    do i = 1, n
        integral = integral + w(i) * x(i)**2.d0
    end do

    print *, "Integral of x^2:"
    print *, "Numerical =", integral
    print *, "Exact     =", 2.d0/3.d0

    integral = 0.d0
    do i = 1, n
        integral = integral + w(i) * x(i)**4.d0
    end do

    print *, "Integral of x^4:"
    print *, "Numerical =", integral
    print *, "Exact     =", 2.d0/5.d0

end program test_gauleg