module norm_mod2
    implicit none
contains
    real function mynorm2(vec_arg) result(res)
        real, dimension(:), intent(in) :: vec_arg
        real :: a = 0.0
        integer :: n, nc
        nc = size(vec_arg, 1)
        do n = 1, nc
            a = a + vec_arg(n)**2
        end do
        res = sqrt(a)
    end function mynorm2
end module norm_mod2