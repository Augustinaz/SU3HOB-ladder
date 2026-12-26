! test_hob_highe.f90
!
! Block-by-block validation of the SU(3)-basis bracket (hob_su3.f90) against
! the classical Talmi-Moshinsky expression of Kamuntavicius et al. evaluated
! by tmb_kam.f90, on the mid-L blocks L = E/2 for E = 2,4,...,26 and
! d = 1, 2, 1/2.  This is the driver behind Table 1 of the article.
!   build: gfortran -O2 -o test_hob_highe test_hob_highe.f90 tmb_kam.o hob_su3.o WignerSymbol.o
!
program test_hob_highe
    use tmb_kam, only: TMB, tmb_kam_init
    use hob_su3
    implicit none

    integer, parameter :: Emax = 26
    real(kind=8), parameter :: dvals(3) = [1.d0, 2.d0, 0.5d0]
    type(hob_solver_t) :: S
    real(kind=8), allocatable :: H(:, :), Gm(:, :)
    real(kind=8) :: d, ref, orthmax, diff, t0, t1
    integer :: idv, E, L, i, j, n

    call hob_init(Emax)
    call tmb_kam_init()

    write (*, '(a)') 'SU(3)-basis HOB block validation vs tmb_kam (Kamuntavicius et al.)'
    write (*, '(a)') 'blocks E = 2,4,...,26  at  L = E/2'
    write (*, '(a)') ''
    write (*, '(a)') '   d    E    L    dim   max|HOB.HOB^T-I|   max|SU3HOB-Kam01|   time[s]'
    do idv = 1, size(dvals)
        d = dvals(idv)
        do E = 2, Emax, 2
            L = E/2
            call cpu_time(t0)
            call hob_prepare(E, L, S)
            if (S%b%ntot == 0) then
                call cpu_time(t1)
                write (*, '(f5.2,2i5,a)') d, E, L, '      (empty block)'
                cycle
            end if
            call hob_eval(S, d, H)
            n = S%b%ntot
            Gm = matmul(H, transpose(H))
            do i = 1, n
                Gm(i, i) = Gm(i, i) - 1.d0
            end do
            orthmax = maxval(abs(Gm))
            diff = 0.d0
            do i = 1, n
                do j = 1, n
                    ref = TMB(E, L, d, S%b%e1(i), S%b%l1(i), E - S%b%e1(i), S%b%l2(i), &
                                  S%b%e1(j), S%b%l1(j), E - S%b%e1(j), S%b%l2(j))
                    diff = max(diff, abs(H(i, j) - ref))
                end do
            end do
            call cpu_time(t1)
            write (*, '(f5.2,3i5,2(6x,es12.4),f10.2)') d, E, L, n, orthmax, diff, t1 - t0
        end do
        write (*, '(a)') ''
    end do

end program test_hob_highe
