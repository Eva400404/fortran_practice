program main_coeff_error
    use legendre_mod
    implicit none

    external gauleg
    external h4bmkp_cc
    external jacobi_to_cartesian
    external spline
    external splint

    integer, parameter :: nx = 32
    integer, parameter :: nphi = 40
    integer, parameter :: lmax = 6
    integer, parameter :: mmax = 6

    integer, parameter :: nRfit = 30
    real(dp), parameter :: Rfit_min = 4.5_dp
    real(dp), parameter :: Rfit_max = 9.0_dp
    integer, parameter :: nRtest = 10
    real(dp), parameter :: Rtest_min = 5.0_dp
    real(dp), parameter :: Rtest_max = 8.8_dp
    integer, parameter :: ntheta_test = 10
    integer, parameter :: nphi_test = 10
    integer, parameter :: maxbasis = 2000

    real(dp), parameter :: pi = 3.14159265358979323846_dp
    real(dp), parameter :: hartree_to_cm = 219474.63137_dp

    real(dp) :: x1grid(nx), wx1(nx)
    real(dp) :: x2grid(nx), wx2(nx)
    real(dp) :: phigrid(nphi), wphi(nphi)

    real(dp) :: Rgrid(nRfit)
    real(dp) :: coeff(nRfit,maxbasis)
    real(dp) :: y2coeff(nRfit,maxbasis)

    integer :: l1list(maxbasis), l2list(maxbasis), mlist(maxbasis)
    integer :: nbasis

    integer :: i, j, k, ir, ib
    integer :: lambda1, lambda2, m

    real(dp) :: R, Rtest
    real(dp) :: r1, r2
    real(dp) :: x1, x2, phi
    real(dp) :: theta1, theta2
    real(dp) :: cc(4,3), dVdcc(4,3)
    real(dp) :: Vfit, Vapprox, vinterp
    real(dp) :: rms_err_cm, max_err_cm, err_cm
    integer :: ntest

    real(dp) :: rms_R
    real(dp) :: max_R
    integer :: nRpoints

    ! Fixed geometry parameters
    r1 = 1.4_dp
    r2 = 1.4_dp

    ! R interpolation grid in bohr
    do ir = 1, nRfit
        Rgrid(ir) = Rfit_min + (Rfit_max - Rfit_min) * real(ir-1,dp) / real(nRfit-1,dp)
    end do

    ! Quadrature grid for coefficients
    call gauleg(-1.0_dp, 1.0_dp, x1grid, wx1, nx)
    call gauleg(-1.0_dp, 1.0_dp, x2grid, wx2, nx)
    call gauleg(0.0_dp, 2.0_dp*pi, phigrid, wphi, nphi)

    !open(newunit=outunit, file="coefficients.csv", status="replace", action="write")
    !write(outunit,'(A)') "lambda1,lambda2,m,coefficient,Vmin,Vmax,range"

    ! ==========================
    ! Build basis list once
    ! ==========================

    nbasis = 0

    do m = 0, mmax
        do lambda1 = 0, lmax
            do lambda2 = 0, lmax

                if (m > lambda1) cycle
                if (m > lambda2) cycle

                ! H2-H2 symmetry
                if (mod(lambda1,2) /= 0) cycle
                if (mod(lambda2,2) /= 0) cycle

                nbasis = nbasis + 1

                l1list(nbasis) = lambda1
                l2list(nbasis) = lambda2
                mlist(nbasis) = m

            end do
        end do
    end do

    print *, "Number of basis functions =", nbasis

    ! ==========================
    ! Compute coefficients at each R
    ! ==========================

    do ir = 1, nRfit

        R = Rgrid(ir)
        print *, "Computing coefficients at R =", R

        do ib = 1, nbasis

            call compute_one_coefficient( &
                R, r1, r2, &
                l1list(ib), l2list(ib), mlist(ib), &
                nx, nphi, &
                x1grid, wx1, x2grid, wx2, phigrid, wphi, &
                coeff(ir,ib) )

        end do
    end do


    !close(outunit)

    !print *, "Number of basis functions = ", nbasis
    !print *, "Coefficients written to coefficients.csv"


    ! ==========================
    ! Spline each coefficient v_i(R)
    ! ==========================

    do ib = 1, nbasis
        call spline(Rgrid, coeff(:,ib), nRfit, 1.0d30, 1.0d30, y2coeff(:,ib))
    end do

    print *, "Finished spline construction."

    ! ==========================
    ! Test reconstruction
    ! ==========================

    rms_err_cm = 0.0_dp
    max_err_cm = 0.0_dp
    ntest = 0

    do ir = 1, nRtest

        ! Test R values different from fitting R values
        Rtest = Rtest_min + (Rtest_max - Rtest_min) * (real(ir,dp)-0.5_dp) / real(nRtest,dp)

        rms_R = 0.0_dp
        max_R = 0.0_dp
        nRpoints = 0

        do i = 1, ntheta_test
            theta1 = (real(i,dp)-0.5_dp)*pi/real(ntheta_test,dp)
            x1 = cos(theta1)

            do j = 1, ntheta_test
                theta2 = (real(j,dp)-0.5_dp)*pi/real(ntheta_test,dp)
                x2 = cos(theta2)

                do k = 1, nphi_test
                    phi = (real(k,dp)-0.5_dp)*2.0_dp*pi/real(nphi_test,dp)

                    call jacobi_to_cartesian(Rtest, r1, r2, x1, x2, phi, cc)
                    call h4bmkp_cc(cc, Vfit, dVdcc, 0)

                    Vapprox = 0.0_dp

                    do ib = 1, nbasis
                        call splint(Rgrid, coeff(:,ib), y2coeff(:,ib), &
                                    nRfit, Rtest, vinterp)

                        Vapprox = Vapprox + vinterp * &
                            basis(l1list(ib), l2list(ib), mlist(ib), x1, x2, phi)
                    end do

                    err_cm = abs(Vfit - Vapprox) * hartree_to_cm

                    rms_R = rms_R + err_cm*err_cm
                    max_R = max(max_R, err_cm)
                    nRpoints = nRpoints + 1

                    rms_err_cm = rms_err_cm + err_cm*err_cm
                    max_err_cm = max(max_err_cm, err_cm)
                    ntest = ntest + 1

                end do
            end do
        end do

        rms_R = sqrt(rms_R / real(nRpoints,dp))

        print *, "R =", Rtest, &
        " RMS =", rms_R, &
        " Max =", max_R
        
    end do

    rms_err_cm = sqrt(rms_err_cm / real(ntest,dp))

    print *, "--------------------------------"
    print *, "Final reconstruction test"
    print *, "lmax =", lmax
    print *, "mmax =", mmax
    print *, "nRfit =", nRfit
    print *, "Number of test points =", ntest
    print *, "Max error cm^-1 =", max_err_cm
    print *, "RMS error cm^-1 =", rms_err_cm

contains

    subroutine compute_one_coefficient(R, r1, r2, lambda1, lambda2, m, &
                                       nx, nphi, x1grid, wx1, x2grid, wx2, &
                                       phigrid, wphi, vcoef)
        implicit none

        integer, intent(in) :: lambda1, lambda2, m
        integer, intent(in) :: nx, nphi
        real(dp), intent(in) :: R, r1, r2
        real(dp), intent(in) :: x1grid(nx), wx1(nx)
        real(dp), intent(in) :: x2grid(nx), wx2(nx)
        real(dp), intent(in) :: phigrid(nphi), wphi(nphi)
        real(dp), intent(out) :: vcoef

        integer :: i, j, k
        real(dp) :: x1, x2, phi
        real(dp) :: basis_val
        real(dp) :: cc(4,3), dVdcc(4,3)
        real(dp) :: Vfit

        vcoef = 0.0_dp

        do i = 1, nx
            x1 = x1grid(i)

            do j = 1, nx
                x2 = x2grid(j)

                do k = 1, nphi
                    phi = phigrid(k)

                    basis_val = basis(lambda1, lambda2, m, x1, x2, phi)

                    call jacobi_to_cartesian(R, r1, r2, x1, x2, phi, cc)
                    call h4bmkp_cc(cc, Vfit, dVdcc, 0)

                    vcoef = vcoef + wx1(i)*wx2(j)*wphi(k)*Vfit*basis_val

                end do
            end do
        end do

    end subroutine compute_one_coefficient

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

end program main_coeff_error