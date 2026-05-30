program norm5
    use norm_mod2
    implicit none
    real, dimension(4) :: my_vec
    real :: r
    my_vec = (/0.1, 0.2, 0.3, 0.4/)
    print*, my_vec
    r = mynorm2(my_vec)
    print*, r
end program norm5