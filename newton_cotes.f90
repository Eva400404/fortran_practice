program newton_cotes
    implicit none

    real :: a, b, h_trap, h_simp
    real :: trap_result, simp_result
    real :: x0, x1, x2

    a = 0.0
    b = 1.0

    ! closed trapezoidal rule
    h_trap = b - a 
    trap_result = (h_trap / 2.0) * (f(a) + f(b))

    !simpson's rule
    x0 = a
    x1 = (a + b) / 2.0
    x2 = b

    h_simp = (b - a) / 2.0
    simp_result = (h_simp / 3.0) * (f(x0) + 4*f(x1) +f(x2))


    print*, "Trapezoidal result = ", trap_result
    print*, "Simpson result = ", simp_result

contains
    real function f(x)
        implicit none
        real, intent(in) :: x

        f = x**2 * exp(-x)
    end function f

end program newton_cotes