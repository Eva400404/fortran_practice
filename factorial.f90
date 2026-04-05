program factorial
    use fac_mod
    implicit none
    integer(8) :: m, n
    read*, n
    m = myfac(n)
    print*, n, ' factorial is ', m
end program factorial