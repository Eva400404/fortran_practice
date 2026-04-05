real(8) function mynorm(xv,yv,zv) result(res)
    real(8), intent(in) :: xv, yv, zv
    real(8) :: a
    a = xv**2 + yv**2 + zv**2
    res = sqrt(a)
end function mynorm

program norm1
    implicit none
    real(8) :: a, x, y, z
    real(8), external :: mynorm
    x = 3.5
    y = 4
    z = 2.34
    a = mynorm(x,y,z)
    print*, a
end program norm1