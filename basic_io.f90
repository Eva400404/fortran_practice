program basic_io
    Implicit none
    Real :: x

    print*, 'Enter a real number:'
    Read*, x

    print*, 'You have entered the number', x
    print*, 'The square of', x, 'is', x*x
end program basic_io
