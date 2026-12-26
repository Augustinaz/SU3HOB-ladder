# ============================================================================
#  SU3HOB-ladder -- harmonic-oscillator (Talmi-Moshinsky) brackets in the
#  SU(3) basis, with the SU(3) > SO(3) isofactors generated internally from
#  the U(2) pseudo-spin ladder operators.  Self-contained: no external SU(3)
#  coupling library is required.
#
#    make            build the validation driver and the CLI
#    make check      run the validation driver against test_hob_su3.ref;
#                    exits with an error if it fails
#    make bench      build the timing / accuracy drivers in bench/
#    make clean
#
#  BLAS/LAPACK is needed only by the bench/ drivers (dsyev, matmul).
# ============================================================================
# Make predefines FC = f77, so `?=' would never take effect; replace the
# built-in default only, leaving a user-supplied FC (command line or
# environment) alone.
ifeq ($(origin FC),default)
FC       = gfortran
endif
FFLAGS  ?= -O2 -Wall -Wno-unused-dummy-argument
LAPACK  ?= -llapack -lblas

OBJ  = WignerSymbol.o hob_su3.o
BENCH = bench/ladder bench/kam_orth bench/cfp_ladder

all: test_hob_su3 test_hob_highe hob

test_hob_su3: $(OBJ) tmb_kam.o test_hob_su3.o
	$(FC) $(FFLAGS) -o $@ $(OBJ) tmb_kam.o test_hob_su3.o

test_hob_highe: $(OBJ) tmb_kam.o test_hob_highe.o
	$(FC) $(FFLAGS) -o $@ $(OBJ) tmb_kam.o test_hob_highe.o

hob: $(OBJ) hob.o
	$(FC) $(FFLAGS) -o $@ $(OBJ) hob.o

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

hob_su3.o: WignerSymbol.o
test_hob_su3.o: hob_su3.o tmb_kam.o
test_hob_highe.o: hob_su3.o tmb_kam.o
hob.o: hob_su3.o

# The driver also prints a wall-clock section, which cannot match across
# machines and is cut off.  The numbers in E format are errors at rounding
# level, which depend on compiler and options: each must be below CHECK_TOL.
# Everything else must be the same as in the reference.
CHECK_TOL = 1e-12
check: test_hob_su3
	@./test_hob_su3 > test_hob_su3.out
	@sed '/^Timing/,$$d' test_hob_su3.out > test_hob_su3.chk
	@LC_ALL=C awk -v tol=$(CHECK_TOL) ' \
	   function num(s) { return s ~ /^[0-9]*\.[0-9]+E[-+][0-9]+$$/ } \
	   NR == FNR { ref[++n] = $$0; next } \
	   { m++; k = split(ref[m], r); ok = (m <= n && k == NF); \
	     for (i = 1; i <= NF && ok; i++) \
	       ok = num(r[i]) ? (num($$i) && $$i + 0 <= tol + 0) : ($$i "" == r[i] ""); \
	     if (!ok) { bad = 1; print "line " m ": " $$0 } } \
	   END { if (m != n) { bad = 1; print m + 0 " lines instead of " n } \
	     print bad ? "FAIL: differs from test_hob_su3.ref" : \
	       "PASS: agrees with test_hob_su3.ref, all errors below " tol; \
	     exit bad }' test_hob_su3.ref test_hob_su3.chk

bench: $(BENCH)

bench/ladder: $(OBJ) bench/ladder.f90
	$(FC) $(FFLAGS) -o $@ bench/ladder.f90 $(OBJ) $(LAPACK)

bench/kam_orth: $(OBJ) tmb_kam.o bench/kam_orth.f90
	$(FC) $(FFLAGS) -o $@ bench/kam_orth.f90 $(OBJ) tmb_kam.o

bench/cfp_ladder: $(OBJ) bench/cfp_ladder.f90
	$(FC) $(FFLAGS) -o $@ bench/cfp_ladder.f90 $(OBJ) $(LAPACK)

# Comparison with the program of V. D. Efros (Mendeley Data 4m594wzv94,
# version 2; GPLv3, not distributed here): make efros OSBRAC=/path/osbrac.f90
OSBRAC ?= osbrac.f90
efros: $(OBJ) bench/efros_cmp.f90
	$(FC) $(FFLAGS) -w -o bench/efros_cmp bench/efros_cmp.f90 $(OSBRAC) $(OBJ) $(LAPACK)

# Comparison with ndsu3lib (github.com/nd-nuclear-theory/ndsu3lib, MIT, not
# distributed here) and WIGXJPF (fy.chalmers.se/subatom/wigxjpf, LGPL, not
# distributed here; build it first with: make lib/libwigxjpf.a mod/fwigxjpf.mod):
#   make ndsu3lib NDSU3LIB=/path/to/ndsu3lib WIGXJPF=/path/to/wigxjpf
# NDPREC: NDSU3LIB_QUAD_GNU (double and quadruple) or NDSU3LIB_DBL (double only)
NDSU3LIB ?= ndsu3lib
WIGXJPF  ?= wigxjpf
NDPREC   ?= NDSU3LIB_QUAD_GNU
ndsu3lib: $(OBJ) bench/ndsu3lib_cmp.f90
	$(FC) $(FFLAGS) -w -D$(NDPREC) -DNDSU3LIB_RACAH_WIGXJPF \
	   -DNDSU3LIB_WSO3_WIGXJPF -I$(WIGXJPF)/mod \
	   -o bench/ndsu3lib_cmp $(NDSU3LIB)/ndsu3lib_tools.F90 \
	   $(NDSU3LIB)/ndsu3lib_coupling_canonical.F90 \
	   $(NDSU3LIB)/ndsu3lib_coupling_su3so3.F90 \
	   bench/ndsu3lib_cmp.f90 $(OBJ) -L$(WIGXJPF)/lib -lwigxjpf $(LAPACK)

clean:
	rm -f *.o *.mod test_hob_su3 test_hob_highe hob $(BENCH) bench/efros_cmp bench/ndsu3lib_cmp test_hob_su3.out test_hob_su3.chk

.PHONY: all check bench efros ndsu3lib clean
