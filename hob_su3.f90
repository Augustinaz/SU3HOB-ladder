! hob_su3.f90
!
! Harmonic-oscillator (Talmi-Moshinsky) brackets computed in the SU(3)
! basis, following:
!
!   R.K. Kalinauskas, A. Stepsys, D. Germanas, S. Mickevicius,
!   "Calculation of harmonic oscillator brackets in SU(3) basis",
!   arXiv:2501.19131 [nucl-th].
!
! Central result implemented here is eq. (49) of the paper:
!
!   <e1 l1 e2 l2 L| T(d) |e1' l1' e2' l2' L> =
!       sum_{J}  Delta0^E2 * d^J_{M,M'}(d) *
!       sum_{alpha=1..alpha0} <l1 l2|J alpha>^{e1 e2 L}
!                             <l1' l2'|J alpha>^{e1' e2' L}
!
! with  E = e1+e2 = e1'+e2',  M = (e1-e2)/2,  M' = (e1'-e2')/2,
! E2 = E/2 - J and Delta0 = det(TM) = -1 (eq. (28)).  d^J_{M,M'} is the
! Wigner D-matrix, eq. (31), of the reflection-containing Talmi-Moshinsky
! matrix, i.e. with a1 = cos(theta), a2 = a3 = sin(theta),
! a4 = -cos(theta)  (eqs. (32)-(34)) and cot^2(theta) = d (eq. (24)).
!
! The SU(3) > SO(3) isofactors <l1 l2|J alpha>^{e1 e2 L} of the group
! chain U(6) > U(3) x U(2) (eq. (12)) are generated numerically:
! the U(2) raising operator J+ = a+(1).a(2), which is an SO(3) scalar,
! is built in the coupled basis |e1 l1, e2 l2 : L M_L>.  The multiplets
! are constructed from the largest J downwards.  In the block M = J the
! members of the multiplets J' > J are already known, and the highest
! weight states of J (the kernel of J+) are the orthogonal complement of
! their span.  They are lowered with J- = (J+)^T, which fixes a consistent
! alpha labelling across all M.  Lowering amplifies any admixture of a
! multiplet J' > J, so that admixture is projected out after every step.
! Checked for every (E,J,L): the multiplicity alpha0 against the Racah
! formula, eq. (38), and J+ |highest weight> = 0.
!
! The Wigner functions are alternating sums which lose digits at large J.
! They are summed in quadruple precision, once per (E,d), and kept.
!
! The reduced matrix elements of a+ used for J+ are
!     <e+1 l+1||a+||e l> = sqrt( (l+1)(e+l+3) / (2l+3) )
!     <e+1 l-1||a+||e l> = sqrt(  l   (e-l+2) / (2l-1) )
! (Clebsch-Gordan convention  <n'l'm'|a+_mu|nlm> = <l m 1 mu|l' m'> <||.||>).
! Taking both branches positive selects the radial phase convention of the
! reference HOB codes (Buck-Merchant / Kamuntavicius et al. [5]); with the
! (-1)^n convention of eq. (2) the l-1 branch is negative, which changes
! every bracket by (-1)^(n1+n2+n1'+n2').
!
module hob_su3
    use WignerSymbol, only: CG, wigner_init
    implicit none
    private

    public :: hob_init, hob_build_basis, hob_prepare, hob_eval
    public :: hob_bracket, hob_state_index, alpha_mult
    public :: hob_basis_t, hob_solver_t

    type :: mat_t
        real(kind=8), allocatable :: a(:, :)
    end type mat_t

    ! coupled two-HO basis |e1 l1, e2 l2 : L> at fixed E = e1+e2,
    ! grouped in blocks of fixed e1 (i.e. fixed M = (e1-e2)/2)
    type :: hob_basis_t
        integer :: E = -1, L = -1
        integer :: ntot = 0
        integer, allocatable :: nblk(:)              ! (0:E) block sizes
        integer, allocatable :: off(:)               ! (0:E) block offsets
        integer, allocatable :: e1(:), l1(:), l2(:)  ! (ntot) state labels
    end type hob_basis_t

    ! one SU(3) irrep tower:  the isofactor vectors <l1 l2|J alpha M>
    ! for all M (blocks e1lo..e1hi), nblk(e1) x nalpha each
    type :: tower_t
        integer :: twoJ = 0, nalpha = 0
        integer :: e1lo = 0, e1hi = 0
        type(mat_t), allocatable :: V(:)
    end type tower_t

    ! W(e1): all tower vectors of block e1 side by side, largest J first;
    ! column range of tower it: cof(it,e1)+1 .. cof(it,e1)+nalpha.
    ! WT is the transpose of W.
    type :: hob_solver_t
        type(hob_basis_t) :: b
        type(mat_t), allocatable :: W(:), WT(:)
        integer, allocatable :: cof(:, :)
        integer :: ntower = 0
        type(tower_t), allocatable :: tw(:)
        logical :: ok = .true.    ! alpha0 agrees with eq. (38), and J+|hw> = 0
    end type hob_solver_t

    integer, parameter :: qp = selected_real_kind(30)

    ! Wigner functions of one (E,d):  t(it)%a(e1-e1lo+1, e1'-e1lo+1) with
    ! it = (E-2J)/2 + 1, e1lo = (E-2J)/2, the phase Delta0^E2 included
    type :: dtab_t
        integer :: E = -1
        real(kind=8) :: d = 0.d0
        type(mat_t), allocatable :: t(:)
    end type dtab_t

    integer, parameter :: ndtab = 32          ! number of (E,d) pairs kept
    type(dtab_t), save, target :: dtab(ndtab)
    integer, save :: idtab = 0
    !$omp threadprivate(dtab, idtab)

contains

    subroutine hob_init(Emax)
        integer, intent(in) :: Emax
        call wigner_init(max(100, 8*Emax + 20), "nmax", 3)
    end subroutine hob_init

    ! Racah multiplicity formula, eqs. (37)-(38):
    ! number alpha0 of occurrences of L in the SU(3) irrep with
    ! lambda = 2J, mu = (E-2J)/2
    integer function alpha_mult(E, twoJ, L) result(a0)
        integer, intent(in) :: E, twoJ, L
        integer :: lm, mu
        lm = twoJ
        mu = (E - twoJ)/2
        a0 = max(0, (lm + mu + 2 - L)/2) - max(0, (lm + 1 - L)/2) &
             - max(0, (mu + 1 - L)/2)
    end function alpha_mult

    subroutine hob_build_basis(E, L, b)
        integer, intent(in) :: E, L
        type(hob_basis_t), intent(out) :: b
        integer :: ie, jl1, jl2, cnt, idx

        b%E = E
        b%L = L
        allocate (b%nblk(0:E), b%off(0:E))
        b%ntot = 0
        do ie = 0, E
            cnt = 0
            do jl1 = mod(ie, 2), ie, 2
                do jl2 = mod(E - ie, 2), E - ie, 2
                    if (jl2 >= abs(L - jl1) .and. jl2 <= L + jl1) cnt = cnt + 1
                end do
            end do
            b%nblk(ie) = cnt
            b%off(ie) = b%ntot
            b%ntot = b%ntot + cnt
        end do
        allocate (b%e1(b%ntot), b%l1(b%ntot), b%l2(b%ntot))
        idx = 0
        do ie = 0, E
            do jl1 = mod(ie, 2), ie, 2
                do jl2 = mod(E - ie, 2), E - ie, 2
                    if (jl2 >= abs(L - jl1) .and. jl2 <= L + jl1) then
                        idx = idx + 1
                        b%e1(idx) = ie
                        b%l1(idx) = jl1
                        b%l2(idx) = jl2
                    end if
                end do
            end do
        end do
    end subroutine hob_build_basis

    integer function hob_state_index(b, e1, l1, l2) result(idx)
        type(hob_basis_t), intent(in) :: b
        integer, intent(in) :: e1, l1, l2
        integer :: i
        idx = 0
        if (e1 < 0 .or. e1 > b%E) return
        do i = b%off(e1) + 1, b%off(e1) + b%nblk(e1)
            if (b%l1(i) == l1 .and. b%l2(i) == l2) then
                idx = i
                return
            end if
        end do
    end function hob_state_index

    ! <e+1 lp || a+ || e l>, CG convention (see header note on phases)
    real(kind=8) function spa(e, l, lp) result(a)
        integer, intent(in) :: e, l, lp
        a = 0.d0
        if (e < 0 .or. l < 0 .or. l > e) return
        if (lp == l + 1) then
            a = sqrt(dble((l + 1)*(e + l + 3))/dble(2*l + 3))
        else if (lp == l - 1 .and. l >= 1) then
            a = sqrt(dble(l*(e - l + 2))/dble(2*l - 1))
        end if
    end function spa

    ! <e1+1 jl1, e2-1 jl2 : L L| J+ |e1 il1, e2 il2 : L L>,  e2 = E-e1
    real(kind=8) function jp_elem(L, E, ie, il1, il2, jl1, jl2) result(s)
        integer, intent(in) :: L, E, ie, il1, il2, jl1, jl2
        real(kind=8) :: A1, A2, c0
        integer :: m1, mu, m1p, m2, m2p
        s = 0.d0
        A1 = spa(ie, il1, jl1)
        if (A1 == 0.d0) return
        A2 = spa(E - ie - 1, jl2, il2)
        if (A2 == 0.d0) return
        do m1 = -il1, il1
            m2 = L - m1
            if (abs(m2) > il2) cycle
            c0 = CG(2*il1, 2*il2, 2*L, 2*m1, 2*m2, 2*L)
            if (c0 == 0.d0) cycle
            do mu = -1, 1
                m1p = m1 + mu
                if (abs(m1p) > jl1) cycle
                m2p = L - m1p
                if (abs(m2p) > jl2) cycle
                s = s + CG(2*jl1, 2*jl2, 2*L, 2*m1p, 2*m2p, 2*L) &
                      *c0 &
                      *CG(2*il1, 2, 2*jl1, 2*m1, 2*mu, 2*m1p) &
                      *CG(2*jl2, 2, 2*il2, 2*m2p, 2*mu, 2*m2)
            end do
        end do
        s = s*A1*A2
    end function jp_elem

    ! table of Delta0^E2 d^J_{M,M'}(d) for all J, M, M' of the shell E:
    ! Wigner D-matrix elements of the Talmi-Moshinsky matrix, eq. (31),
    ! with a1 = cos(theta), a2 = a3 = sin(theta), a4 = -cos(theta),
    ! cot^2(theta) = d (eqs. (22)-(24), (32)-(34)).  The sums alternate
    ! and are done in quadruple precision.
    subroutine get_dtab(E, d, p)
        integer, intent(in) :: E
        real(kind=8), intent(in) :: d
        type(dtab_t), pointer, intent(out) :: p
        real(kind=qp) :: f(0:E), rf(0:E), ct(0:E), st(0:E), s, term
        integer :: i, it, n, im, jm, k, kmin, kmax, dmm, jmm

        do i = 1, ndtab
            if (dtab(i)%E == E .and. dtab(i)%d == d) then
                p => dtab(i)
                return
            end if
        end do
        idtab = mod(idtab, ndtab) + 1
        p => dtab(idtab)
        p%E = E
        p%d = d
        if (allocated(p%t)) deallocate (p%t)
        allocate (p%t(E/2 + 1))

        f(0) = 1
        ct(0) = 1
        st(0) = 1
        do i = 1, E
            f(i) = f(i - 1)*i
            ct(i) = ct(i - 1)*sqrt(real(d, qp)/(1 + real(d, qp)))
            st(i) = st(i - 1)*sqrt(1/(1 + real(d, qp)))
        end do
        rf = sqrt(f)

        do it = 1, E/2 + 1
            n = E - 2*(it - 1)                     ! n = 2J
            allocate (p%t(it)%a(0:n, 0:n))
            do jm = 0, n                           ! jm = J+M'
                do im = 0, jm                      ! im = J+M
                    dmm = im - jm
                    jmm = n - im
                    kmin = max(0, -dmm)
                    kmax = min(jmm, jm)
                    s = 0
                    do k = kmin, kmax
                        term = ct(jm - k + jmm - k)*st(2*k + dmm) &
                               /(f(k)*f(jmm - k)*f(jm - k)*f(k + dmm))
                        if (mod(jmm - k, 2) /= 0) term = -term
                        s = s + term
                    end do
                    s = s*rf(im)*rf(jmm)*rf(jm)*rf(n - jm)
                    if (mod(it - 1, 2) /= 0) s = -s      ! Delta0^E2
                    p%t(it)%a(im, jm) = real(s, kind=8)
                    p%t(it)%a(jm, im) = real(s, kind=8)
                end do
            end do
        end do
    end subroutine get_dtab

    ! orthonormal basis K(n,nk) of the orthogonal complement of the
    ! orthonormal columns of W(n,r), nk = n-r: Gram-Schmidt with pivoting
    ! on the columns of 1 - W W^T, every vector orthogonalized twice
    subroutine complement(n, r, W, nk, K)
        integer, intent(in) :: n, r, nk
        real(kind=8), intent(in) :: W(n, r)
        real(kind=8), intent(out) :: K(n, nk)
        real(kind=8) :: res(n), v(n)
        integer :: i, j, ip, pass

        do i = 1, n
            res(i) = 1.d0 - sum(W(i, :)**2)        ! norm^2 of column i
        end do
        do j = 1, nk
            ip = maxloc(res, 1)
            v = 0.d0
            v(ip) = 1.d0
            do pass = 1, 3
                v = v - matmul(W, matmul(v, W))
                if (j > 1) v = v - matmul(K(:, 1:j - 1), matmul(v, K(:, 1:j - 1)))
                v = v/sqrt(sum(v*v))
            end do
            K(:, j) = v
            res = res - v*v
        end do
    end subroutine complement

    ! build the basis and all isofactor towers for given (E, L);
    ! this is the d-independent part (SO(3) -> SU(3) transformation),
    ! reusable for any number of Talmi-Moshinsky parameters d
    subroutine hob_prepare(E, L, S)
        integer, intent(in) :: E, L
        type(hob_solver_t), intent(out) :: S
        type(mat_t), allocatable :: jp(:)
        integer, allocatable :: nc(:), isw(:)
        real(kind=8), allocatable :: V(:, :), Vn(:, :)
        real(kind=8) :: xn
        integer :: ie, i, j, gi, gj, twoJ, e1h, e1lo, nh, nk, it, twoMup, r, n

        call hob_build_basis(E, L, S%b)
        allocate (S%tw(E/2 + 1), S%W(0:E), S%WT(0:E), S%cof(E/2 + 1, 0:E))
        allocate (nc(0:E))
        S%ntower = 0
        S%cof = 0
        nc = 0
        if (S%b%ntot == 0) return
        do ie = 0, E
            allocate (S%W(ie)%a(S%b%nblk(ie), S%b%nblk(ie)))
        end do

        ! J+ block matrices: jp(ie) maps block ie -> block ie+1.  Exchange
        ! of the two oscillators turns J+ into J-, which gives
        ! jp(E-1-ie) from jp(ie); isw is the exchanged state.
        allocate (jp(0:max(0, E - 1)), isw(S%b%ntot))
        do ie = 0, E
            do j = S%b%off(ie) + 1, S%b%off(ie) + S%b%nblk(ie)
                isw(j) = hob_state_index(S%b, E - ie, S%b%l2(j), S%b%l1(j)) &
                         - S%b%off(E - ie)
            end do
        end do
        do ie = 0, E - 1
            allocate (jp(ie)%a(S%b%nblk(ie + 1), S%b%nblk(ie)))
        end do
        do ie = 0, (E + 1)/2 - 1
            do j = 1, S%b%nblk(ie)
                gj = S%b%off(ie) + j
                do i = 1, S%b%nblk(ie + 1)
                    gi = S%b%off(ie + 1) + i
                    xn = jp_elem(L, E, ie, S%b%l1(gj), S%b%l2(gj), &
                                 S%b%l1(gi), S%b%l2(gi))
                    jp(ie)%a(i, j) = xn
                    jp(E - 1 - ie)%a(isw(gj), isw(gi)) = xn
                end do
            end do
        end do

        it = 0
        do twoJ = E, mod(E, 2), -2
            e1h = (E + twoJ)/2
            e1lo = (E - twoJ)/2
            nh = S%b%nblk(e1h)
            ! highest weight states: complement, in the block M = J, of the
            ! multiplets with larger J
            r = nc(e1h)
            nk = nh - r
            if (nk /= alpha_mult(E, twoJ, L)) S%ok = .false.
            if (nk <= 0) cycle
            if (allocated(V)) deallocate (V)
            allocate (V(nh, nk))
            call complement(nh, r, S%W(e1h)%a(:, 1:r), nk, V)
            ! they must be annihilated by J+
            if (e1h < E) then
                if (S%b%nblk(e1h + 1) > 0) then
                    if (maxval(abs(matmul(jp(e1h)%a, V))) > 1.d-9*(E + 1)) S%ok = .false.
                end if
            end if
            it = it + 1
            S%tw(it)%twoJ = twoJ
            S%tw(it)%nalpha = nk
            S%tw(it)%e1lo = e1lo
            S%tw(it)%e1hi = e1h
            allocate (S%tw(it)%V(e1lo:e1h))
            ! lower with J- = (J+)^T down to M = -J
            do ie = e1h, e1lo, -1
                if (ie < e1h) then
                    twoMup = 2*(ie + 1) - E
                    xn = sqrt(dble(twoJ*(twoJ + 2) - twoMup*(twoMup - 2))/4.d0)
                    Vn = matmul(transpose(jp(ie)%a), V)/xn
                    n = nc(ie)
                    if (n > 0) Vn = Vn - matmul(S%W(ie)%a(:, 1:n), &
                                                matmul(transpose(S%W(ie)%a(:, 1:n)), Vn))
                    call move_alloc(Vn, V)
                end if
                S%cof(it, ie) = nc(ie)
                S%W(ie)%a(:, nc(ie) + 1:nc(ie) + nk) = V
                nc(ie) = nc(ie) + nk
                S%tw(it)%V(ie)%a = V
            end do
        end do
        S%ntower = it
        do ie = 0, E
            if (nc(ie) /= S%b%nblk(ie)) S%ok = .false.
            S%WT(ie)%a = transpose(S%W(ie)%a)
        end do
    end subroutine hob_prepare

    ! full HOB matrix for the prepared (E, L) and given d, eq. (49): one
    ! matrix product per pair of blocks, with all J side by side; the
    ! bracket matrix is symmetric, so only half of the pairs are computed
    subroutine hob_eval(S, d, H)
        type(hob_solver_t), intent(in) :: S
        real(kind=8), intent(in) :: d
        real(kind=8), allocatable, intent(out) :: H(:, :)
        type(dtab_t), pointer :: p
        real(kind=8), allocatable :: Y(:, :), B(:, :)
        integer :: E, it, id, ie, je, lo, ni, nj, oi, oj, a, na

        E = S%b%E
        allocate (H(S%b%ntot, S%b%ntot))
        if (S%b%ntot == 0) return
        call get_dtab(E, d, p)
        do je = 0, E
            nj = S%b%nblk(je)
            if (nj == 0) cycle
            oj = S%b%off(je)
            do ie = 0, je
                ni = S%b%nblk(ie)
                if (ni == 0) cycle
                oi = S%b%off(ie)
                if (allocated(Y)) deallocate (Y)
                allocate (Y(min(ni, nj), ni))      ! weighted W(ie)^T
                a = 0
                do it = 1, S%ntower
                    lo = S%tw(it)%e1lo
                    if (ie < lo .or. je > S%tw(it)%e1hi) exit
                    na = S%tw(it)%nalpha
                    id = lo + 1
                    Y(a + 1:a + na, :) = p%t(id)%a(ie - lo, je - lo) &
                                         *S%WT(ie)%a(a + 1:a + na, :)
                    a = a + na
                end do
                if (a == 0) then
                    H(oi + 1:oi + ni, oj + 1:oj + nj) = 0.d0
                    H(oj + 1:oj + nj, oi + 1:oi + ni) = 0.d0
                    cycle
                end if
                B = matmul(S%W(je)%a(:, 1:a), Y(1:a, :))
                H(oj + 1:oj + nj, oi + 1:oi + ni) = B
                if (ie /= je) H(oi + 1:oi + ni, oj + 1:oj + nj) = transpose(B)
            end do
        end do
    end subroutine hob_eval

    ! single bracket <e1 l1, e2 l2 : L| T(d) |e1p l1p, e2p l2p : L>
    real(kind=8) function hob_bracket(S, e1, l1, e2, l2, e1p, l1p, e2p, l2p, d) &
        result(val)
        type(hob_solver_t), intent(in) :: S
        integer, intent(in) :: e1, l1, e2, l2, e1p, l1p, e2p, l2p
        real(kind=8), intent(in) :: d
        type(dtab_t), pointer :: p
        integer :: it, ib, ik, lo

        val = 0.d0
        if (e1 + e2 /= S%b%E .or. e1p + e2p /= S%b%E) return
        ib = hob_state_index(S%b, e1, l1, l2)
        ik = hob_state_index(S%b, e1p, l1p, l2p)
        if (ib == 0 .or. ik == 0) return
        ib = ib - S%b%off(e1)
        ik = ik - S%b%off(e1p)
        call get_dtab(S%b%E, d, p)
        do it = 1, S%ntower
            if (e1 < S%tw(it)%e1lo .or. e1 > S%tw(it)%e1hi) cycle
            if (e1p < S%tw(it)%e1lo .or. e1p > S%tw(it)%e1hi) cycle
            lo = S%tw(it)%e1lo
            val = val + p%t(lo + 1)%a(e1 - lo, e1p - lo) &
                  *dot_product(S%tw(it)%V(e1)%a(ib, :), S%tw(it)%V(e1p)%a(ik, :))
        end do
    end function hob_bracket

end module hob_su3
