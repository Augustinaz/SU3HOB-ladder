! kam_orth.f90 -- orthonormality of the classical route (tmb_kam) and its
! deviation from the ladder route, over every block of one shell, d = 1/3.
!   usage: kam_orth E
!   build: gfortran -O2 -o kam_orth kam_orth.f90 tmb_kam.o hob_su3.o WignerSymbol.o
program kam_orth
    use hob_su3
    use tmb_kam, only: TMB, tmb_kam_init
    implicit none
    type(hob_solver_t) :: S
    real(kind=8), allocatable :: H(:,:), K(:,:), G(:,:)
    real(kind=8) :: ol, ok, df
    real(kind=8), parameter :: d = 1.d0/3.d0
    integer :: E, L, n, i, j, nmax
    character(len=32) :: arg
    call get_command_argument(1, arg); read (arg, *) E
    call hob_init(E); call tmb_kam_init()
    ol = 0; ok = 0; df = 0; nmax = 0
    do L = 0, E
        call hob_prepare(E, L, S)
        n = S%b%ntot
        if (n == 0) cycle
        nmax = max(nmax, n)
        if (allocated(H)) deallocate (H)
        call hob_eval(S, d, H)
        if (allocated(K)) deallocate (K)
        allocate (K(n, n))
        do j = 1, n
            do i = 1, n
                K(i, j) = TMB(E, L, d, S%b%e1(i), S%b%l1(i), E - S%b%e1(i), S%b%l2(i), &
                              S%b%e1(j), S%b%l1(j), E - S%b%e1(j), S%b%l2(j))
            end do
        end do
        df = max(df, maxval(abs(H - K)))
        G = matmul(H, transpose(H)); do i = 1, n; G(i, i) = G(i, i) - 1.d0; end do
        ol = max(ol, maxval(abs(G)))
        G = matmul(K, transpose(K)); do i = 1, n; G(i, i) = G(i, i) - 1.d0; end do
        ok = max(ok, maxval(abs(G)))
    end do
    write (*, '(2i6,3es14.3)') E, nmax, ol, ok, df
end program
