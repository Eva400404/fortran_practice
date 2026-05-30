program file_output
implicit none
    integer :: u, ios
    real, dimension(5) :: v = (/1.1, 1.2, 1.3, 1.4, 1.5/)

    open(unit=u, iostat=ios, file='myfile.txt', status='replace', action='write')

    if(ios == 0) then
        write(u, '(5f10.5)') v
        close(u)
    else
        print '(a25)', 'Error: file not opened'
    end if
end program file_output