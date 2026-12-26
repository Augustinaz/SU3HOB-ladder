! ndsu3lib_cmp.f90 -- brackets with the isofactors of ndsu3lib (J. Herko et
! al., Eur. Phys. J. A 62 (2026) 95; github.com/nd-nuclear-theory/ndsu3lib,
! MIT, not redistributed here) against the ladder route, d = 1/3, every L of
! one shell.  The isofactors are the coefficients (e1,0)x(e2,0) -> (2J,E/2-J),
! times the phase (-1)^(n1+n2); the evaluation is hob_eval for both routes.
!   build: see "make ndsu3lib"          usage: ndsu3lib_cmp E [mode]
! mode 0 (default): the extremal SU(3)-SU(2)xU(1) coefficients and the
!   orthonormalization matrices are calculated once and reused;
! mode 1: one call of calculate_coupling_su3so3 for every (l1,l2).
! Columns: E, n_max, mode, times [s]: ladder isofactors, ndsu3lib isofactors,
!   evaluation; max|HOB.HOB^T-I| of the ladder and ndsu3lib routes; largest
!   difference of the brackets; blocks with non-finite brackets, which are
!   left out of the errors.
program ndsu3lib_cmp
    use, intrinsic :: iso_c_binding, only: c_bool
    use hob_su3
    use ndsu3lib_tools
    use ndsu3lib_coupling_su3so3
    implicit none
    type(hob_solver_t) :: S
    real(kind=8), allocatable :: H(:, :), K(:, :), w(:, :, :, :), wc(:, :, :, :)
    real(kind=8), allocatable :: m1(:, :, :, :), m3(:, :)
    integer, allocatable :: p1(:), p2(:), q2(:)
    real(kind=8) :: t0, t1, tl, tn, te, ol, on, df, ph
    type(su3irrep) :: i1, i2, i3
    integer :: E, L, mode, it, ie, je, r, g, l1, l2, na, n, nmax, nf, I3x, J3x, numb, c, md
    character(len=16) :: a
    call get_command_argument(1, a); read (a, *) E
    mode = 0
    if (command_argument_count() > 1) then
        call get_command_argument(2, a); read (a, *) mode
    end if
    call hob_init(E)
    call initialize_ndsu3lib(.true._c_bool, .false._c_bool, max(E, 1))
    tl = 0; tn = 0; te = 0; ol = 0; on = 0; df = 0; nf = 0; nmax = 0
    do L = 0, E
        call wall(t0); call hob_prepare(E, L, S); call wall(t1); tl = tl + t1 - t0
        n = S%b%ntot
        if (n == 0) cycle
        nmax = max(nmax, n)
        if (allocated(H)) deallocate (H)
        call hob_eval(S, 1.d0/3.d0, H)

        call wall(t0)
        if (mode == 0) then
            allocate (m1(1, 1, 0:E, 0:E))
            do ie = 0, E
                do l1 = mod(ie, 2), ie, 2
                    call calculate_orthonormalization_matrix(0, 1, su3irrep(ie, 0), l1, 1, m1(:, :, l1, ie))
                end do
            end do
        end if
        do it = 1, S%ntower
            na = S%tw(it)%nalpha
            i3 = su3irrep(S%tw(it)%twoJ, (E - S%tw(it)%twoJ)/2)
            allocate (w(1, 1, na, 1))
            if (mode == 0) then
                I3x = merge(1, 0, i3%lambda < i3%mu); J3x = 1 - I3x
                allocate (m3(na, na))
                call calculate_orthonormalization_matrix(I3x, J3x, i3, L, na, m3)
            end if
            do ie = S%tw(it)%e1lo, S%tw(it)%e1hi
                je = E - ie
                if (S%b%nblk(ie) == 0) cycle
                i1 = su3irrep(ie, 0); i2 = su3irrep(je, 0)
                if (mode == 0) then
                    md = (ie + 1)*(je + 1)**2
                    allocate (wc(0:ie, 0:je, 0:je, 1), p1(md), p2(md), q2(md))
                    call calculate_coupling_canonical_extremal(i1, i2, i3, I3x, 1, numb, wc, p1, p2, q2)
                end if
                c = S%cof(it, ie)
                do r = 1, S%b%nblk(ie)
                    g = S%b%off(ie) + r; l1 = S%b%l1(g); l2 = S%b%l2(g)
                    if (mode == 0) then
                        call calculate_coupling_su3so3_internal(0, 1, i1, l1, 1, m1(:, :, l1, ie), &
                            0, 1, i2, l2, 1, m1(:, :, l2, je), I3x, i3, L, na, m3, 1, numb, wc, p1, p2, q2, w)
                    else
                        call calculate_coupling_su3so3(i1, l1, 1, i2, l2, 1, i3, L, na, 1, w)
                    end if
                    ph = merge(1.d0, -1.d0, mod((ie - l1)/2 + (je - l2)/2, 2) == 0)
                    S%W(ie)%a(r, c + 1:c + na) = ph*w(1, 1, :, 1)
                end do
                if (mode == 0) deallocate (wc, p1, p2, q2)
            end do
            deallocate (w)
            if (mode == 0) deallocate (m3)
        end do
        if (mode == 0) deallocate (m1)
        call wall(t1); tn = tn + t1 - t0
        do ie = 0, E
            S%WT(ie)%a = transpose(S%W(ie)%a)
        end do
        if (allocated(K)) deallocate (K)
        call wall(t0); call hob_eval(S, 1.d0/3.d0, K); call wall(t1); te = te + t1 - t0
        ol = max(ol, orth(H, n))
        if (.not. all(abs(K) < 1.d10)) then
            nf = nf + 1; cycle
        end if
        on = max(on, orth(K, n)); df = max(df, maxval(abs(H - K)))
    end do
    write (*, '(2i6,i3,3f11.4,3es11.3,i4)') E, nmax, mode, tl, tn, te, ol, on, df, nf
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
