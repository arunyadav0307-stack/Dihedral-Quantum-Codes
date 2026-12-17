"""T29 -- Complete the Q8 distance-bound proof audit (continue T23-T28).

Part A  reconstruct the original Theorem 3.8 proof chain (printed + A.3 replay)
Part B  rectangular Lemma 3.7 (Kunneth identity, numeric re-verification)
Part C  reduced-pair audit: restricted CSS failure, the proof's own
        CSS-by-construction pair, printed shape mismatch (no substitution)
Part D  Lemma 3.7 hypotheses vs the matrices arising in the Q8 proof
        (printed narrative; checks feed Part E)
Part E  cohorts: verify ALL previously established examples
        (13 T23 + 69 T25 + 30 T26 + 140 T28-fresh = 252), including a
        re-verification of every numerical obligation of the Task 28
        derivation, restricted CSS measurements, and T27's affine criterion
Part F  final decisions + proof-dependency diagram (printed)

No git.  The distance-bound statement is NOT modified; no general claim.
"""
import numpy as np

# ===========================================================================
# Section 0 -- foundations: audited T25 prefix
# ===========================================================================
_T25 = open('verification/t25_zero_extension_audit.py').read()
_CUT = _T25.index('# ===========================================================================\n'
                  '# PART A')
exec(compile(_T25[:_CUT], 't25prefix', 'exec'), globals())
print('\n' + '=' * 72)
print('SECTION 0 -- T25 prefix loaded (check/tag, def210, crafts, MITM, build_I)')
print('=' * 72)

Q5 = 5
E = [tuple(x) for x in ELEMS]
EIDX = {g: i for i, g in enumerate(E)}
assert E[0] == (0, 0)


def ginv(i):
    xi = E[i]
    for j, y in enumerate(E):
        if EIDX[mul(xi, y)] == 0:
            return j
    raise AssertionError


def Lreg(a):
    M = np.zeros((8, 8), dtype=np.int64)
    for g in range(8):
        for h in range(8):
            M[g, h] = a[EIDX[mul(E[g], E[ginv(h)])]] % Q5
    return M


def Rreg(a):
    M = np.zeros((8, 8), dtype=np.int64)
    for g in range(8):
        for h in range(8):
            M[g, h] = a[EIDX[mul(E[ginv(h)], E[g])]] % Q5
    return M


def fresh_def210(A, B, q):
    """Def 2.10 rebuilt independently from the paper text (T28 Part B.3)."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    An = np.zeros((8 * mA, 8 * nA), dtype=np.int64)
    Bn = np.zeros((8 * mB, 8 * nB), dtype=np.int64)
    for i in range(mA):
        for j in range(nA):
            An[8 * i:8 * i + 8, 8 * j:8 * j + 8] = Lreg(A[i, j]).T % q
    for i in range(mB):
        for j in range(nB):
            Bn[8 * i:8 * i + 8, 8 * j:8 * j + 8] = Rreg(B[i, j]) % q
    HX = np.zeros((8 * mA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    HZ = np.zeros((8 * nA * nB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    for i in range(mA):
        for j in range(nA):
            M8 = An[8 * i:8 * i + 8, 8 * j:8 * j + 8]
            for s in range(mB):
                HX[8 * (i * mB + s):8 * (i * mB + s + 1),
                   8 * (j * mB + s):8 * (j * mB + s + 1)] = M8
    for i in range(mA):
        for s in range(mB):
            for t in range(mB):
                HX[8 * (i * mB + s):8 * (i * mB + s + 1),
                   8 * nA * mB + 8 * (i * nB + t):
                   8 * nA * mB + 8 * (i * nB + t + 1)] = \
                    (-Bn[8 * s:8 * s + 8, 8 * t:8 * t + 8]) % q
    for j in range(nA):
        for t in range(nB):
            for r in range(mB):
                HZ[8 * (j * nB + t):8 * (j * nB + t + 1),
                   8 * (j * mB + r):8 * (j * mB + r + 1)] = \
                    Bn[8 * r:8 * r + 8, 8 * t:8 * t + 8].T % q
    for j in range(nA):
        for t in range(nB):
            for u in range(mA):
                HZ[8 * (j * nB + t):8 * (j * nB + t + 1),
                   8 * nA * mB + 8 * (u * nB + t):
                   8 * nA * mB + 8 * (u * nB + t + 1)] = \
                    An[8 * u:8 * u + 8, 8 * j:8 * j + 8].T % q
    return HX % q, HZ % q


# ===========================================================================
# PART A -- reconstruct the original proof chain
# ===========================================================================
print('\n' + '=' * 72)
print('PART A -- original Theorem 3.8 proof chain (from the rendered source)')
print('=' * 72)
print("""
  Source: paper pages 12-13 (proof_p12.png / proof_p13.png, superseding OCR).
  Notation: l_A = [G_A : G_AB], l_B = [G_B : G_AB]; the proof replaces
  a_ij, b_ij by L_{G_AB}(a_ij)^T (blocks of size |G_A| over a G_AB basis)
  and R_{G_AB}(b_ij):  sharpA = [L_{G_AB}(a_ij)^T],  Bsharp = [R_{G_AB}(b_ij)],
  boldA = sharpA (+) I_{l_B},  boldB = I_{l_A} (+) Bsharp,
  HX = [boldA (+) I_{mB}, -I_{mA} (+) boldB],
  HZ = [I_{nA} (+) boldB, -boldA (+) I_{nB}]        (as typeset; note the
  minus and the missing transposes vs Def 2.10 -- catalogued by T25 B.4).

  IMPLICATION CHAIN (each step: hypotheses -> conclusion):

  [I1]  hypothesis:  c in C(HX),  w_H(c) < floor(d0 / |G_AB|).
  [I2]  support -> index sets:  I_A subset [mA lA], I_B subset [mB lB] label
        the sharpA/Bsharp columns incident to c; J = I_A x [lB mB] u
        I_B x [lA mA]; physical I; |J_mu| = |G_AB| |I_mu| <= |G_AB| w_H(c).
        IMPLICIT HYPOTHESIS (the identification): the F_q-columns of the
        unfolded sharpA/Bsharp columns coincide with the physical columns
        of HX (and similarly on the HZ side).  Printed form: DISPROVED
        (T25 B.2/B.3 -- shape and rowspace mismatch); corrected form:
        SUPPORTED, not proved for all admissible matrices (T26 F.1/F.2).
  [I3]  count -> full column rank:  |J_mu| <= |G_AB| w_H(c) < d0 gives at
        most d0-1 columns; a dependency would yield a codeword of weight
        < d0 (scalar, using I2's identification), contradicting d0;
        hence dim C(sharpA[I_A]) = dim C(Bsharp[I_B]) = 0.
        Depends on I2 (distance link) -- arithmetic itself is exact.
  [I4]  Lemma 3.7 over F_q[G_AB] (abelian) with the rectangular extension
        (full column rank is the operative hypothesis, T25 C.1-C.3):
        dim LP(sharpA[I_A], Bsharp[I_B]) = 0  =>
        C(HX[J]) = C(HZ[J])^perp.  The proof's own reduced pair is an LP
        pair over the abelian G_AB, hence CSS BY CONSTRUCTION (Def 2.10 +
        Prop 2.9 / kron commutation).  Gate note: the CORRECTED physical
        reduction fails CSS (T26), so this step cannot be routed through
        the physical restrictions.
  [I5]  membership -> zero-extension:  c[J] in C(HX[J]) by construction
        (needs I2's identification on HX)  =>  c[J] in C(HZ[J])^perp  =>
        zero-extend on [2 mA mB] \\ I  =>  c in C(HZ)^perp.
        DISPUTED STEP: the bare implication is false (T25 A.3); the exact
        condition is S n K != empty (T27 A.1); proved for the Task 23
        recipe's c (T28 D.1); general case OPEN.
  [I6]  symmetric argument for c in C(HZ) with w < floor(d0/|G_AB|)
        =>  c in C(HX)^perp;  hence no nontrivial logical below
        floor(d0/|G_AB|)  =>  D >= floor(d0/|G_AB|) = floor(d0/2) for Q8.
        Depends on I5 (both directions use the same zero-extension).

  Status: I1 hypothesis; I2 GAP (printed disproved / corrected unproved);
  I3 exact given I2; I4 valid for the proof's own pair, gate fails for the
  corrected physical pair; I5 GAP (general implication unproved, bare form
  false); I6 inherits I5.  => the chain does NOT currently prove the bound.
""")

# A.1: replay of T25 A.3 -- the bare stmt2 => stmt3 implication is false
Hce = np.array([[1, 1]], dtype=np.int64)
cce = np.array([1, 0], dtype=np.int64)
Ice = [0]
r_stmt3 = (my_rank(Hce, Q5)
           == my_rank(np.vstack([Hce, cce.reshape(1, -1)]), Q5))
r_stmt2 = (my_rank(Hce[:, Ice], Q5)
           == my_rank(np.vstack([Hce[:, Ice], cce[Ice].reshape(1, -1)]),
                      Q5))
check('A.1 T25 A.3 replay: stmt2 (restricted membership) TRUE while '
      'stmt3 (full membership) FALSE -- bare implication invalid',
      bool(r_stmt2) and not bool(r_stmt3),
      'stmt2=%s stmt3=%s (c=(1,0) not in rowspace([1 1]))'
      % (bool(r_stmt2), bool(r_stmt3)))

# ===========================================================================
# PART B -- rectangular Lemma 3.7 (Kunneth identity, numeric)
# ===========================================================================
print('\n' + '=' * 72)
print('PART B -- rectangular Lemma 3.7: Kunneth identity re-verification')
print('=' * 72)


def expand_Z(M):
    """F_5[Z]-matrix (entries alpha + beta z) -> F_5 via rho = [[a,b],[b,a]]."""
    r, c = M.shape[:2]
    out = np.zeros((2 * r, 2 * c), dtype=np.int64)
    for i in range(r):
        for j in range(c):
            a, b = int(M[i, j, 0]) % Q5, int(M[i, j, 1]) % Q5
            out[2 * i:2 * i + 2, 2 * j:2 * j + 2] = [[a, b], [b, a]]
    return out


def lp_pair_rect(Ahat, Bhat):
    """Rectangular LP pair in Def 2.10 pattern (row/col = r,c of factors)."""
    rA, cA = Ahat.shape
    rB, cB = Bhat.shape
    HX = np.hstack([np.kron(Ahat, np.eye(rB, dtype=np.int64)),
                    (-np.kron(np.eye(rA, dtype=np.int64), Bhat)) % Q5]) % Q5
    HZ = np.hstack([np.kron(np.eye(cA, dtype=np.int64), Bhat.T % Q5),
                    np.kron(Ahat.T % Q5, np.eye(cB, dtype=np.int64))]) % Q5
    return HX, HZ


_rg = np.random.default_rng(2900)
_ok_full = 0
_ok_rand = 0
for _ in range(20):                       # full column rank -> k = 0
    A_ = _rg.integers(0, Q5, size=(4, 4, 2))
    B_ = _rg.integers(0, Q5, size=(4, 4, 2))
    Ah, Bh = expand_Z(A_), expand_Z(B_)
    Ah[:8, :8] = np.eye(8, dtype=np.int64)      # expanded 4x4 -> 8x8 full rank
    Bh[:8, :8] = np.eye(8, dtype=np.int64)
    HX, HZ = lp_pair_rect(Ah, Bh)
    css = not ((HX @ HZ.T) % Q5).any()
    k = (HX.shape[1] - my_rank(HX, Q5)) - my_rank(HZ, Q5)
    if css and k == 0:
        _ok_full += 1
for _ in range(20):                       # random rectangular -> identity
    A_ = _rg.integers(0, Q5, size=(5, 3, 2))
    B_ = _rg.integers(0, Q5, size=(4, 2, 2))
    Ah, Bh = expand_Z(A_), expand_Z(B_)
    HX, HZ = lp_pair_rect(Ah, Bh)
    css = not ((HX @ HZ.T) % Q5).any()
    k = (HX.shape[1] - my_rank(HX, Q5)) - my_rank(HZ, Q5)
    rA_, rB_ = my_rank(Ah, Q5), my_rank(Bh, Q5)
    h1A, h0A = Ah.shape[1] - rA_, Ah.shape[0] - rA_
    h1B, h0B = Bh.shape[1] - rB_, Bh.shape[0] - rB_
    if css and k == h1A * h0B + h0A * h1B:
        _ok_rand += 1
check('B.1 rectangular LP pairs over F_q[Z] are CSS and satisfy k = 0 '
      'under full column rank (20 trials)', _ok_full == 20, '%d/20' % _ok_full)
check('B.2 Kunneth identity k = h1A*h0B + h0A*h1B exact on random '
      'rectangular pairs (20 trials)', _ok_rand == 20, '%d/20' % _ok_rand)
print('  [B] lemma statement: H abelian, factors over F_q[H] with full '
      'column rank (squareness unused) =>\n       dim LP = 0.  Numeric: '
      'identity holds with or without full column rank.')

# ===========================================================================
# PART C -- reduced-pair audit (no substitution of corrected restrictions)
# ===========================================================================
print('\n' + '=' * 72)
print('PART C -- reduced-pair audit: three distinct objects, kept separate')
print('=' * 72)
print("""
  Object 1 -- PHYSICAL RESTRICTIONS (H_X[:,I], H_Z[:,I]): what the bound
    must ultimately justify.  CSS FAILS: H_X H_Z^T = 0 (full, Prop 2.9) but
    restriction drops the outside-I columns, H_X[:,I] H_Z[:,I]^T =
    -sum over columns outside I of outer products  (T26 D.3), nonzero for
    the proof's low-weight I.  Measured below on all 252 instances.
  Object 2 -- CORRECTED ORBIT REDUCTION (T26): z-folded F_q[Z]-matrices
    with E o R = id; a genuine reduction of Object 1 for arbitrary
    admissible matrices, but reduced CSS <=> restricted CSS (*-homomorphism,
    T26 C.1), so it inherits Object 1's failure and is NOT an LP pair.
  Object 3 -- THE PROOF'S OWN REDUCED PAIR (source, pages 12-13):
    sharpA[I_A] (mA lA x |I_A| over F_q[G_AB]), Bsharp[I_B], with
      HX[J] = [sharpA[I_A] (+) I_mB, -I_mA (+) Bsharp[I_B]]
      HZ[J] = [I_{|IA|} (+) Bsharp[I_B]^T, sharpA[I_A]^T (+) I_{|IB|}]
    This is a Def 2.10-pattern pair over the ABELIAN G_AB, hence CSS BY
    CONSTRUCTION (checked numerically in Part B) and Lemma 3.7 applies to
    it (rectangular version, full column rank from [I3]).
    RELATION TO PHYSICAL: the printed identification is DISPROVED -- T25
    B.2 (rowspace rank 2 vs physical 13/22) and B.3 (shape mismatch: the
    printed HX[J] dropped the l_A/l_B tensor factors).  The shape
    arithmetic is re-verified per instance below (C.1).  A corrected
    identification is supported (T26 F.1/F.2) but not proved for all
    admissible matrices.  No silent substitution is made here: verdicts
    in Part E keep Objects 1 and 3 separate.
""")

# ===========================================================================
# PART E -- cohorts: all previously established examples (252 instances)
# ===========================================================================
print('=' * 72)
print('PART E -- executable checks on all previously established examples')
print('=' * 72)

PAIRS_X = [(1, 3), (3, 1), (3, 3), (3, 2), (2, 3),
           (1, 3), (3, 1), (3, 3), (3, 2), (2, 3)]
PAIRS_Y = [(1, 3), (3, 1), (3, 3), (3, 2)]
AUDIT = []


def audit29(tag_, A, B, cohort, d0=None):
    """All per-instance obligations: T28 derivation re-verification,
    T27 affine criterion, restricted CSS measurement, printed shape."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    nA, nB = mA, mB

    HXf, HZf = fresh_def210(A, B, Q5)
    HXa, HZa = my_def210(A, B, Q5)
    fresh_eq = (np.array_equal(HXf, HXa % Q5)
                and np.array_equal(HZf, HZa % Q5))

    # -- T28 derivation obligations ------------------------------------
    cols = [HXf[:, p] % Q5 for p in range(HXf.shape[1])]
    nozero = all(cols[p].any() for p in range(len(cols)))
    # (ii) col_0 single-row support with value 1
    nz0 = np.nonzero(cols[0])[0]
    col0_single = (len(nz0) == 1 and int(cols[0][nz0[0]]) == 1)
    # (iii) columns proportional to col_0 = {0, 8 nA mB}
    writers = []
    for p in range(len(cols)):
        for a in range(1, Q5):
            if not ((a * cols[p] + cols[0]) % Q5).any():
                writers.append(p)
                break
    writers_ok = writers == [0, 8 * nA * mB]
    # (iv) MITM singles-dict hit at q_=0, b=1
    single = {}
    for p in range(len(cols)):
        for a in range(1, Q5):
            single[tuple(int(x) for x in (a * cols[p]) % Q5)] = (p, a)
    key_m = tuple(int(x) for x in ((-cols[0]) % Q5))
    hit = single.get(key_m)
    mech_ok = hit is not None and hit[0] == 8 * nA * mB and hit[1] == 1
    # (v) HZ row 0 formula; (vi) recipe c equals it
    expect = np.zeros(HZf.shape[1], dtype=np.int64)
    expect[0] = 1
    expect[8 * nA * mB] = 1
    row0_ok = np.array_equal(HZf[0] % Q5, expect)
    w5, c5 = min_scalar_weight(HXf, Q5, 5)
    c_is_row = bool(c5 is not None and np.array_equal(c5 % Q5, HZf[0] % Q5))

    # -- I, affine criterion (T27) --------------------------------------
    lab = my_lab(mA, mB, nA, nB)
    cuse = (c5 % Q5) if c5 is not None else expect
    IA, IB, I = my_build_I(cuse, lab, mA, mB, Q5)
    Iset = set(int(x) for x in I)
    supp_I = set(int(x) for x in np.nonzero(cuse)[0]) <= Iset
    Ic = [p for p in range(HZf.shape[1]) if p not in Iset]
    y = np.zeros(HZf.shape[0], dtype=np.int64)
    y[0] = 1
    S_ok = bool(not np.any((HZf[:, I].T @ y - cuse[I]) % Q5))
    K_ok = bool(not Ic or not np.any((HZf.T @ y)[Ic] % Q5))
    y0 = my_solve(HZf[:, I].T, cuse[I], Q5)
    y0_ok = bool(y0 is not None
                 and not np.any((HZf[:, I].T @ y0 - cuse[I]) % Q5)
                 and (not Ic or not np.any((HZf.T @ y0)[Ic] % Q5)))

    # -- Object 1: restricted CSS measurement ---------------------------
    prod = (HXf[:, I] @ HZf[:, I].T) % Q5
    css_phys = not prod.any()          # True = restricted CSS HOLDS
    css_nnz = int(np.count_nonzero(prod))

    # -- Object 3: printed shape arithmetic (T25 B.3) -------------------
    # physical A-side / B-side columns of I
    nA_side = sum(1 for p in I if p < 8 * nA * mB)
    nB_side = len(I) - nA_side
    # J_A = I_A x [lB mB]  =>  |I_A| = nA_side / (lB * mB), lB = 2
    lA = lB = 2
    if nA_side % (lB * mB) or nB_side % (lA * mA):
        split_ok = False
        iA = iB = -1
    else:
        split_ok = True
        iA = nA_side // (lB * mB)
        iB = nB_side // (lA * mA)
    # printed HX[J] cols (F_q[G_AB]) vs printed HZ[J] cols required
    if split_ok:
        hx_cols = iA * mB + mA * iB
        hz_cols = iA * lB * mB + mA * lA * iB
        shape_mismatch = (hx_cols != hz_cols) and hz_cols == 2 * hx_cols
    else:
        shape_mismatch = False

    rec = dict(tag=tag_, cohort=cohort, fresh_eq=fresh_eq, nozero=nozero,
               col0_single=col0_single, writers=writers_ok, mech=mech_ok,
               row0=row0_ok, c_is_row=c_is_row, supp_I=supp_I,
               S=S_ok, K=K_ok, y0=y0_ok, css_phys=css_phys,
               css_nnz=css_nnz, split=split_ok, shape=shape_mismatch,
               w=int(w5) if w5 is not None else None,
               d0=(int(d0) if d0 is not None and np.isfinite(d0) else None))
    AUDIT.append(rec)
    return rec


def cohort_checks(name, recs, n_expected=None):
    n = len(recs)
    check('%s: instances audited' % name,
          n_expected is None or n == n_expected, 'got %d' % n)
    for key, label in [
            ('fresh_eq', 'fresh Def 2.10 == audited builder'),
            ('nozero', 'T28-(i) no zero column of HX'),
            ('col0_single', 'T28-(ii) col_0 single-row support, value 1'),
            ('writers', 'T28-(iii) cols proportional to col_0 = {0, 8nAmB}'),
            ('mech', 'T28-(iv) MITM singles-dict writer = (8nAmB, 1)'),
            ('row0', 'T28-(v) HZ[0,:] = e_0 + e_{8nAmB}'),
            ('c_is_row', 'T28 theorem: recipe c == HZ[0,:] (lambda=1)'),
            ('supp_I', 'supp(c) subset I (build_I)'),
            ('S', 'T27 A.1: y=e_0 solves restricted block (S)'),
            ('K', 'T27 A.1: y=e_0 in K'),
            ('y0', 'canonical restricted certificate in K'),
            ('split', 'I-split divides by l*m (printed-shape input)'),
            ('shape', 'T25 B.3 printed HX/J vs HZ/J shape mismatch (2x)')]:
        bad = [r['tag'] for r in recs if not r[key]]
        check('%s: %s' % (name, label), not bad,
              '%d/%d failed%s' % (len(bad), n,
                                  ('; e.g. ' + ', '.join(bad[:3])) if bad
                                  else ''))
    held = [r['tag'] for r in recs if r['css_phys']]
    print('  [%s] restricted CSS holds on %d/%d (expected 0); '
          'sample nnz=%s' % (name, len(held), n,
                             [r['css_nnz'] for r in recs[:3]]))
    return held


# --- E.1: 13 T23 (seed 2301, exact t23 eligibility) -----------------------
_rng = np.random.default_rng(2301)
_c1 = []
for _k, (mA, mB) in enumerate(PAIRS_X):
    A_, B_, _ = make_cross_craft(mA, mB, _rng, kind='place')
    _c1.append(('X-(%d,%d)#%d' % (mA, mB, _k), A_, B_))
for _k, (mA, mB) in enumerate(PAIRS_Y):
    A_, B_, _ = make_cross_craft(mA, mB, _rng, kind='two')
    _c1.append(('Y-(%d,%d)#%d' % (mA, mB, _k), A_, B_))
E1 = []
for (tg, A_, B_) in _c1:
    d_ = my_factor_ds(A_, B_, Q5)
    d0_ = d_[4]
    if d0_ is None or not np.isfinite(d0_):
        continue
    cap_ = max(0, d0_ // 2 - 1)
    if cap_ < 1:
        continue
    w_, c_ = min_scalar_weight(my_def210(A_, B_, Q5)[0], Q5, min(5, cap_))
    if c_ is None or w_ is None or not (w_ < d0_ // 2):
        continue
    E1.append(audit29(tg, A_, B_, 'E1-T23', d0_))
held1 = cohort_checks('E.1 (13 T23, seed 2301)', E1, 13)

# --- E.2: 69 T25-fresh + 30 T26-fresh (exact t27 loops) ------------------
E2 = []
_n2 = 0
for _seed in range(2511, 2516):
    _rg = np.random.default_rng(_seed)
    _cands = []
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
            _cands.append(('T25F1(%d,%d)#s%d' % (mm, nn, _seed),
                           A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
            _cands.append(('T25F2(%d,%d)#s%d' % (mm, nn, _seed),
                           A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (nm, A_, B_, mm, nn) in _cands:
        d_ = my_factor_ds(A_, B_, Q5)
        d0_ = d_[4]
        if d0_ is None or d0_ < 6:
            continue
        HX_, _HZ_ = my_def210(A_, B_, Q5)
        w_, c_ = min_scalar_weight(HX_, Q5, min(5, d0_ // 2 - 1))
        if c_ is None or w_ is None or not (w_ < d0_ // 2):
            continue
        E2.append(audit29(nm, A_, B_, 'E2-T25', d0_))
        _n2 += 1
check('E.2 cohort 2: exactly the 69 T25 fresh eligible (seeds 2511-2515)',
      _n2 == 69, 'got %d' % _n2)

_n3c = 0
_n3 = 0
for _seed in range(2601, 2606):
    _rg = np.random.default_rng(_seed)
    _cands = []
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
            _cands.append(('T26F1(%d,%d)#s%d' % (mm, nn, _seed),
                           A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
            _cands.append(('T26F2(%d,%d)#s%d' % (mm, nn, _seed),
                           A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (nm, A_, B_, mm, nn) in _cands:
        d_ = my_factor_ds(A_, B_, Q5)
        d0_ = d_[4]
        if d0_ is None or not np.isfinite(d0_):
            continue
        cap_ = max(0, d0_ // 2 - 1)
        if cap_ < 1:
            continue
        w_, c_ = min_scalar_weight(my_def210(A_, B_, Q5)[0], Q5,
                                   min(5, cap_))
        if c_ is None or w_ is None or not (w_ < d0_ // 2):
            continue
        _n3c += 1
        if _n3 >= 30:
            continue
        E2.append(audit29(nm, A_, B_, 'E3-T26', d0_))
        _n3 += 1
check('E.2 cohort 3: the 30 T26 fresh analyzed (seeds 2601-2605, '
      'first 30 eligible)', _n3 == 30, 'got %d (eligible %d)'
      % (_n3, _n3c))
held2 = cohort_checks('E.2 (99 non-T23 of the 112)', E2)

# --- E.3: 140 fresh (T28 cohort, seeds 2801-2810) ------------------------
E3 = []
for _seed in range(2801, 2811):
    _rg = np.random.default_rng(_seed)
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
        except Exception:                      # noqa: BLE001
            continue
        E3.append(audit29('F1-(%d,%d)#s%d' % (mm, nn, _seed), A_, B_,
                          'E4-fresh', None))
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
        except Exception:                      # noqa: BLE001
            continue
        E3.append(audit29('F2-(%d,%d)#s%d' % (mm, nn, _seed), A_, B_,
                          'E4-fresh', None))
held3 = cohort_checks('E.3 (fresh seeds 2801-2810)', E3, 140)

_ALL = E1 + E2 + E3
check('E.4 total = 252 previously established examples audited',
      len(_ALL) == 252, 'got %d' % len(_ALL))
check('E.5 Task 28 derivation re-verified on all 252 (obligations '
      '(i)-(vi) + c = HZ[0,:])',
      all(r['fresh_eq'] and r['nozero'] and r['col0_single']
          and r['writers'] and r['mech'] and r['row0'] and r['c_is_row']
          for r in _ALL),
      '%d/252' % sum(r['fresh_eq'] and r['nozero'] and r['col0_single']
                     and r['writers'] and r['mech'] and r['row0']
                     and r['c_is_row'] for r in _ALL))
check('E.6 T27 affine criterion instance-level facts on all 252 '
      '(supp subset I, S n K, canonical y0 in K)',
      all(r['supp_I'] and r['S'] and r['K'] and r['y0'] for r in _ALL),
      '%d/252' % sum(r['supp_I'] and r['S'] and r['K'] and r['y0']
                     for r in _ALL))
# restricted CSS: established set (13 T23 + 30 T26 = 43) must fail; report
# the fresh total without asserting beyond the established scope
_estab = [r for r in _ALL if r['cohort'] in ('E1-T23', 'E3-T26')]
check('E.7 restricted CSS fails on all 43 previously analyzed instances '
      '(T26 scope)', all(not r['css_phys'] for r in _estab),
      '%d held of %d' % (sum(r['css_phys'] for r in _estab), len(_estab)))
_n_held = sum(r['css_phys'] for r in _ALL)
print('  [E] restricted CSS holds on %d/252 total (measure-only beyond '
      'the established 43)' % _n_held)
check('E.8 printed-pair shape mismatch (T25 B.3) re-verified on all 252',
      all(r['shape'] for r in _ALL), '%d/252' % sum(r['shape'] for r in _ALL))
_ws = sorted(set(r['w'] for r in _ALL))
print('  [E] weights observed: %s (all c are the MITM minimum, lambda=1 '
      'row multiples)' % _ws)

# ===========================================================================
# PART D/F -- dependency diagram and final decisions (printed)
# ===========================================================================
print('\n' + '=' * 72)
print('PART F -- proof-dependency diagram')
print('=' * 72)
print("""
  [I1] c in C(HX), w_H(c) < floor(d0/|G_AB|)                    (hypothesis)
    |
  [I2] support -> index sets I_A, I_B, J, I;  |J_mu| = |G_AB||I_mu|
    |     IDENTIFICATION of unfolded sharpA/Bsharp columns with physical
    |     columns                                   *** GAP: printed form
    |                                                 DISPROVED (T25 B.2/B.3);
    |                                                 corrected form unproved
    |                                                 for all admissible (T26) ***
  [I3] <= d0-1 columns -> full column rank -> dim C = 0          (exact given I2)
    |
  [I4] Lemma 3.7 (rectangular, abelian F_q[G_AB]) -> dim LP = 0
    |     -> C(HX[J]) = C(HZ[J])^perp
    |     VALID for the proof's own pair (CSS by construction; Part B);
    |     gate FAILS for the corrected physical reduction (CSS 0/43, T26)
  [I5] c[J] in C(HX[J]) -> c[J] in C(HZ[J])^perp -> zero-extend
    |     -> c in C(HZ)^perp
    |     *** GAP: bare implication false (T25 A.3); exact condition
    |     S n K != empty (T27 A.1); proved for the T23 recipe's c
    |     (T28 D.1); general low-weight c OPEN ***
  [I6] symmetric for C(HZ) -> no logical below floor(d0/|G_AB|)
        -> D >= floor(d0/2)                            (inherits I5)

  Verdicts (Part E of the task):
  1. Task 23 construction-specific zero-extension: PROVED (T28 D.1,
     obligations re-verified on 252/252 here).
  2. Full Q8 Theorem 3.8 distance bound: NEITHER PROVED NOR DISPROVED
     -- gaps I2 (general identification) and I5 (zero-extension for every
     low-weight codeword) remain; no counterexample to the bound exists
     in scope (searched instances all satisfy it).
  3. Narrower family now provable: for the Task 3.8 craft family,
     D >= 2 is proved (no zero column of HX => no weight-1 codeword);
     D >= floor(d0/2) for the family would additionally require excluding
     exotic weight-2 proportional pairs and covering weight-3 vectors for
     ALL admissible draws -- NOT established.  Membership/zero-extension
     for the recipe's specific c is proved (T28).
  4. Valid counterexample to the bound: NONE FOUND (T27 D: 130 eligible
     candidates, 0; T25 E.2: 69+14, 0) -- absence is evidence only.

  Smallest missing mathematical statements:
  M1  physical-to-reduced identification for all admissible matrices
      (corrected form of I2: expanded sharpA/Bsharp columns = physical
      columns, entrywise, for every admissible (A,B,I));
  M2  zero-extension for every low-weight physical codeword:
      S n K != empty whenever c in C(HX), supp(c) subset I,
      w_H(c) < floor(d0/|G_AB|)  (or an argument replacing it);
  M3  reconciliation of the proof's printed full HZ (minus, no
      transposes) with Def 2.10's HZ -- the source formulas disagree
      (T25 B.4 c/d), so the chain must be read against Def 2.10;
  M4  for the family-wide bound: exclusion of exotic weight-2 pairs and
      a no-weight-3 argument for arbitrary admissible draws.
""")

# ===========================================================================
print('=' * 72)
print('checks: %d/%d OK, %d FAIL' % (TOTAL - FAIL, TOTAL, FAIL))
print('RESULT: ' + ('ALL %d CHECKS PASSED' % TOTAL if FAIL == 0
                    else '%d CHECKS FAILED' % FAIL))
print('=' * 72)
if FAIL:
    raise SystemExit(1)
