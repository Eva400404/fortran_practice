program test_triple_integral
    use legendre_mod

    implicit none
    external gauleg
    external h4bmkp_cc
    external jacobi_to_cartesian

    integer, parameter :: nx = 10
    integer, parameter :: nphi = 10
    double precision, parameter :: pi = 3.14159265358979323846d0

    double precision :: x1grid(nx), wx1(nx)
    double precision :: x2grid(nx), wx2(nx)
    double precision :: phigrid(nphi), wphi(nphi)

    integer :: i, j, k
    integer :: lambda1, lambda2, m
    double precision :: x1, x2, phi
    double precision :: vcoef
    double precision :: basis_val, Vval

    real(dp) :: R, r1, r2
    real(dp) :: cc(4,3), dVdcc(4,3)
    real(dp) :: Vfit, Vmin, Vmax

    ! Choose the coefficient you want to calculate
    lambda1 = 3
    lambda2 = 3
    m = 1
    R = 8.d0
    r1 = 1.4_dp
    r2 = 1.4_dp

    Vmin = 1.0d30
    Vmax = -1.0d30

    ! Generate quadrature points and weights
    call gauleg(-1.d0, 1.d0, x1grid, wx1, nx)
    call gauleg(-1.d0, 1.d0, x2grid, wx2, nx)
    call gauleg(0.d0, 2.d0*pi, phigrid, wphi, nphi)

    vcoef = 0.d0

    do i = 1, nx
        x1 = x1grid(i)

        do j = 1, nx
            x2 = x2grid(j)

            do k = 1, nphi
                phi = phigrid(k)

                ! Basis function u_lambda1,lambda2,m
                basis_val = basis(lambda1, lambda2, m, x1, x2, phi)

                call jacobi_to_cartesian(R, r1, r2, x1, x2, phi, cc)
                call h4bmkp_cc(cc, Vfit, dVdcc, 0)
                Vval = Vfit
                Vmin = min(Vmin, Vfit)
                Vmax = max(Vmax, Vfit)

                vcoef = vcoef + wx1(i)*wx2(j)*wphi(k)*Vval*basis_val

            end do
        end do
    end do

    print *, "lambda1, lambda2, m = ", lambda1, lambda2, m
    print *, "Coefficient = ", vcoef

    print *, "Vmin =", Vmin
    print *, "Vmax =", Vmax
    print *, "Range =", Vmax - Vmin

contains

    function basis(l1, l2, m, x1, x2, phi) result(val)
        use legendre_mod
        implicit none

        integer, intent(in) :: l1, l2, m
        real(dp), intent(in) :: x1, x2, phi
        real(dp) :: val
        real(dp) :: phi_part
        real(dp), parameter :: pi = 3.14159265358979323846_dp

        if (m == 0) then
            phi_part = 1.0_dp / sqrt(2.0_dp*pi)
        else
            phi_part = cos(real(m, dp)*phi) / sqrt(pi)
        end if

        val = assoc_legendre(l1, m, x1) * &
              assoc_legendre(l2, m, x2) * &
              phi_part

    end function basis

end program test_triple_integral