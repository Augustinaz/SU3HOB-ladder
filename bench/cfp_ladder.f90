! cfp_ladder.f90 -- one shell of the ladder route at d = 1/3.  Columns:
!   E, n_max, prepare, evaluate, sum [s, best of nrep], max|HOB.HOB^T-I|,
!   largest departure of a CFP eigenvalue of P13+P23 from an integer,
!   blocks with non-finite brackets, blocks failing the internal checks,
!   diagonalization time [s].       usage: cfp_ladder E [nrep]
program cfp_ladder
    use hob_su3
    implicit none
    type(hob_solver_t) :: S
    real(8), allocatable :: H(:,:), G(:,:), B(:,:), w(:), wk(:)
    real(8) :: t0,t1,t2,t3,tp,te,td,o,eps,bp,be,d
    integer :: E,L,n,nmax,i,j,m,p,info,nf,nbad,nrep,ir
    integer, allocatable :: idx(:)
    character(16) :: a
    call get_command_argument(1,a); read(a,*) E
    nrep=1
    if (command_argument_count()>1) then
        call get_command_argument(2,a); read(a,*) nrep
    end if
    call hob_init(E)
    bp=1d99; be=1d99; o=0; eps=0; nf=0; nbad=0; nmax=0; td=0
    do ir=1,nrep
        tp=0; te=0
        d=(1.d0/3.d0)*(1+1d-9*(ir-1))      ! new d each time: no table reuse
        do L=0,E
            call wall(t0); call hob_prepare(E,L,S); call wall(t1)
            n=S%b%ntot; if(n==0) cycle
            if (allocated(H)) deallocate(H)
            call hob_eval(S,d,H); call wall(t2)
            tp=tp+t1-t0; te=te+t2-t1
            if (ir>1) cycle
            nmax=max(nmax,n); if(.not.S%ok) nbad=nbad+1
            if (.not.all(abs(H)<1d10)) then
                nf=nf+1; cycle
            end if
            if (allocated(G)) deallocate(G)
            allocate(G(n,n)); call dgemm('N','T',n,n,n,1.d0,H,n,H,n,0.d0,G,n)
            do i=1,n; G(i,i)=G(i,i)-1; end do
            o=max(o,maxval(abs(G)))
            call wall(t2)
            do p=0,1
                idx=pack([(i,i=1,n)],mod(S%b%l1(1:n),2)==p); m=size(idx); if(m==0) cycle
                B=H(idx,idx)
                do j=1,m; do i=1,m
                    B(i,j)=B(i,j)*(1+(-1)**(S%b%l2(idx(i))+S%b%l2(idx(j))))
                end do; end do
                if (allocated(w)) deallocate(w,wk)
                allocate(w(m),wk(64*m+64))
                call dsyev('N','U',m,B,m,w,wk,size(wk),info)
                eps=max(eps,maxval(abs(w-nint(w))))
            end do
            call wall(t3); td=td+t3-t2
        end do
        bp=min(bp,tp); be=min(be,te)
    end do
    write(*,'(2i6,3f10.4,2es11.3,2i4,f9.3)') E,nmax,bp,be,bp+be,o,eps,nf,nbad,td
contains
    subroutine wall(t)
        real(8),intent(out)::t
        integer(8)::c,cr
        call system_clock(c,cr); t=dble(c)/cr
    end subroutine
end program
