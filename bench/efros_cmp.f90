! efros_cmp.f90 -- ladder route against the recursive program OSBRAC of
! V. D. Efros, Comput. Phys. Commun. 292 (2023) 108852 (Mendeley Data
! 4m594wzv94, version 2, GPLv3; not redistributed here).
!   build: gfortran -O2 -o efros_cmp efros_cmp.f90 osbrac.f90 WignerSymbol.o hob_su3.o -lblas
!   usage: efros_cmp E [nrep]
! One line per shell E, over every L, d = 1/3:
!   times [s], best of nrep: ladder prepare+eval of shell E; its eval part
!   alone (the cost of each further d); ladder over the
!   shells E, E-2, ... ; OSBRAC (NQMAX = E), which always returns all of
!   those shells together;
!   max|HOB.HOB^T-I| of shell E for both; largest element-wise difference.
program efros_cmp
    use hob_su3
    implicit none
    type(hob_solver_t) :: S
    real(kind=8), allocatable :: H(:,:), K(:,:), brac(:,:,:,:,:)
    real(kind=8) :: d, co, si, t0, t1, t2, tl, tv, tall, te, bl, bv, ball, be, ol, oe, df
    integer :: E, L, i, j, n, nmax, nrep, ir, m, k1, nn, kk, npm, e1, l1, l2, e2, mp, np, Es
    logical :: first
    character(len=32) :: arg
    nrep = 1
    call get_command_argument(1, arg); read (arg, *) E
    if (command_argument_count() > 1) then
        call get_command_argument(2, arg); read (arg, *) nrep
    end if
    call hob_init(E)
    bl = huge(1.d0); ball = bl; be = bl; bv = bl
    do ir = 1, nrep
        ! a new d in every repetition, so that no table is reused
        d = (1.d0/3.d0)*(1.d0 + 1.d-9*(ir - 1))
        co = sqrt(d/(1.d0 + d)); si = sqrt(1.d0/(1.d0 + d))
        tall = 0
        do Es = mod(E, 2), E, 2
            tl = 0; tv = 0
            do L = 0, Es
                call wall(t0)
                call hob_prepare(Es, L, S)
                call wall(t2)
                if (S%b%ntot > 0) then
                    if (allocated(H)) deallocate (H)
                    call hob_eval(S, d, H)
                end if
                call wall(t1); tl = tl + t1 - t0; tv = tv + t1 - t2
            end do
            tall = tall + tl
        end do
        bl = min(bl, tl); bv = min(bv, tv); ball = min(ball, tall)
        te = 0; ol = 0; oe = 0; df = 0; nmax = 0
        do L = 0, E
            nn = mod(E - L, 2); kk = (E - L)/2; npm = L - nn
            if (npm < 0) cycle
            allocate (brac(0:L, 0:kk, 0:kk, 0:kk, 0:kk))
            if (ir == 1) then
                call hob_prepare(E, L, S)
                n = S%b%ntot; nmax = max(nmax, n)
                if (allocated(H)) deallocate (H)
                call hob_eval(S, d, H)
                if (allocated(K)) deallocate (K)
                allocate (K(n, n)); K = 0
            end if
            first = .true.
            do m = 0, kk
                do k1 = 0, npm
                    call wall(t0)
                    call OSBRAC(k1, m, L, E, co, si, first, brac)
                    call wall(t1); te = te + t1 - t0
                    if (ir > 1) cycle
                    do j = 1, n
                        l1 = S%b%l1(j); l2 = S%b%l2(j)
                        if (l1 /= m + k1 + nn .or. l2 /= m - k1 + L) cycle
                        e1 = S%b%e1(j); e2 = E - e1
                        do i = 1, n
                            mp = (S%b%l1(i) + S%b%l2(i) - L - nn)/2
                            np = (S%b%l1(i) - S%b%l2(i) + L - nn)/2
                            K(i, j) = brac(np, (S%b%e1(i) - S%b%l1(i))/2, mp, (e1 - l1)/2, (e2 - l2)/2)
                        end do
                    end do
                end do
                first = .false.
            end do
            deallocate (brac)
            if (ir == 1) then
                ol = max(ol, orth(H, n)); oe = max(oe, orth(K, n))
                df = max(df, maxval(abs(H - K)))
            end if
        end do
        be = min(be, te)
        if (ir == 1) write (*, '(2i6,a,3es12.3)', advance='no') E, nmax, ' |', ol, oe, df
    end do
    write (*, '(a,4f10.4)') ' |', bl, bv, ball, be
contains
    real(kind=8) function orth(A, n)
        integer, intent(in) :: n
        real(kind=8), intent(in) :: A(n, n)
        real(kind=8), allocatable :: G(:, :)
        integer :: i
        allocate (G(n, n))
        call dgemm('N', 'T', n, n, n, 1.d0, A, n, A, n, 0.d0, G, n)
        do i = 1, n
            G(i, i) = G(i, i) - 1.d0
        end do
        orth = maxval(abs(G))
    end function
    subroutine wall(t)
        real(kind=8), intent(out) :: t
        integer(kind=8) :: c, cr
        call system_clock(c, cr); t = dble(c)/dble(cr)
    end subroutine
end program
