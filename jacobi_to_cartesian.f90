subroutine jacobi_to_cartesian(R, r1, r2, x1, x2, phi, cc)
    use legendre_mod, only: dp
    implicit none

    real(dp), intent(in) :: R, r1, r2
    real(dp), intent(in) :: x1, x2, phi
    real(dp), intent(out) :: cc(4,3)

    real(dp) :: s1, s2
    real(dp) :: r1vec(3), r2vec(3), Rvec(3)

    s1 = sqrt(max(0.0_dp, 1.0_dp - x1*x1))
    s2 = sqrt(max(0.0_dp, 1.0_dp - x2*x2))

    ! Molecule 1 bond vector
    r1vec(1) = r1 * s1
    r1vec(2) = 0.0_dp
    r1vec(3) = r1 * x1

    ! Molecule 2 bond vector
    r2vec(1) = r2 * s2 * cos(phi)
    r2vec(2) = r2 * s2 * sin(phi)
    r2vec(3) = r2 * x2

    ! Center-of-mass separation vector
    Rvec(1) = 0.0_dp
    Rvec(2) = 0.0_dp
    Rvec(3) = R

    ! Atom 1 and 2: first H2 molecule
    cc(1,:) = -0.5_dp * r1vec(:)
    cc(2,:) =  0.5_dp * r1vec(:)

    ! Atom 3 and 4: second H2 molecule
    cc(3,:) = Rvec(:) - 0.5_dp * r2vec(:)
    cc(4,:) = Rvec(:) + 0.5_dp * r2vec(:)

end subroutine jacobi_to_cartesian