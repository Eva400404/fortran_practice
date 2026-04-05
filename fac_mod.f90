module fac_mod
    implicit none
contains
    integer(8) recursive function myfac(n) result(res)
        integer(8), intent(in) :: n
        if (n<2) then
            res = 1
        else
            res = n*myfac(n-1)
        end if
    end function myfac
end module