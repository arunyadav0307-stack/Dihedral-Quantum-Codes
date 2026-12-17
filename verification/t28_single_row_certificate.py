"""T28 — Prove the single-row certificate for the Task 23 Q8 construction.

Parts:
  A  exact construction recovered from the Task 23 script (t23_finite_d0_search)
  B  symbolic derivation of H_Z[k,:] from Def 2.10 and proof search -> row
  C  support containment supp(H_Z[k,:]) subset I
  D  zero-extension theorem via Task 27's affine criterion
  E  independent verification: 13 T23 + 112 T27-audited + >=30 fresh,
     symbolic formula compared against an INDEPENDENT rebuild of Def 2.10
  F  correction of the Task 27 report's false rowspace claim (A.2 example)

No git operations.  The distance bound statement is untouched.
"""
import numpy as np

# ===========================================================================
# Section 0 -- foundations: exec the audited T25 prefix (builders, checks)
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
assert E[0] == (0, 0), 'ELEMS must start with the identity'


def ginv(i):
    """Inverse of ELEMS[i] inside Q8 (by definition of the group table)."""
    xi = E[i]
    for j, y in enumerate(E):
        if EIDX[mul(xi, y)] == 0:
            return j
    raise AssertionError('no inverse for %s' % (xi,))


def Lreg(a):
    """Left regular representation: L(a)[g,h] = a[g h^{-1}] (paper, Sec. 2)."""
    M = np.zeros((8, 8), dtype=np.int64)
    for g in range(8):
        for h in range(8):
            M[g, h] = a[EIDX[mul(E[g], E[ginv(h)])]] % Q5
    return M


def Rreg(a):
    """Right regular representation: R(a)[g,h] = a[h^{-1} g] (paper, Sec. 2)."""
    M = np.zeros((8, 8), dtype=np.int64)
    for g in range(8):
        for h in range(8):
            M[g, h] = a[EIDX[mul(E[ginv(h)], E[g])]] % Q5
    return M


def fresh_def210(A, B, q):
    """Definition 2.10 rebuilt independently from the paper's text.

    A^ = [L(a_ij)^T], B^ = [R(b_ij)],
    HX = [A^ (+) I_mB, -I_mA (+) B^],  HZ = [I_nA (+) (B^)^T, (A^)^T (+) I_nB],
    where (+) is the slot-index tensor: block((x,s),(y,t)) = delta * block,
    with rows ordered (slot-pair, group) exactly as in the physical layout.
    No entry-wise delta formulas from the audited scripts are used.
    """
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
    # HX A-block: rows (i,s,g'), cols (j,r,g) = delta_sr * An[(i,g'),(j,g)]
    for i in range(mA):
        for j in range(nA):
            M8 = An[8 * i:8 * i + 8, 8 * j:8 * j + 8]
            for s in range(mB):
                HX[8 * (i * mB + s):8 * (i * mB + s + 1),
                   8 * (j * mB + s):8 * (j * mB + s + 1)] = M8
    # HX B-block: rows (i,s,g'), cols (u,t,g) = -delta_iu * Bn[(s,g'),(t,g)]
    for i in range(mA):
        for s in range(mB):
            for t in range(mB):
                HX[8 * (i * mB + s):8 * (i * mB + s + 1),
                   8 * nA * mB + 8 * (i * nB + t):
                   8 * nA * mB + 8 * (i * nB + t + 1)] = \
                    (-Bn[8 * s:8 * s + 8, 8 * t:8 * t + 8]) % q
    # HZ A-block: rows (j,t,g), cols (j',r',g) = delta_jj' * (Bn^T)[(t,.),(r,.)]
    for j in range(nA):
        for t in range(nB):
            for r in range(mB):
                HZ[8 * (j * nB + t):8 * (j * nB + t + 1),
                   8 * (j * mB + r):8 * (j * mB + r + 1)] = \
                    Bn[8 * r:8 * r + 8, 8 * t:8 * t + 8].T % q
    # HZ B-block: rows (j,t,g), cols (u,t,g') = delta_tt' * (An^T)[(j,.),(u,.)]
    for j in range(nA):
        for t in range(nB):
            for u in range(mA):
                HZ[8 * (j * nB + t):8 * (j * nB + t + 1),
                   8 * nA * mB + 8 * (u * nB + t):
                   8 * nA * mB + 8 * (u * nB + t + 1)] = \
                    An[8 * u:8 * u + 8, 8 * j:8 * j + 8].T % q
    return HX % q, HZ % q


# ===========================================================================
# PART A -- exact construction recovered from the Task 23 script
# ===========================================================================
print('\n' + '=' * 72)
print('PART A -- exact construction specification (from t23 source, not inference)')
print('=' * 72)
print("""
  Source of truth: verification/t23_finite_d0_search.py (retrieved, not
  inferred).  Exact parameterization:

  (A1) Matrices A, B: make_cross_craft(mA, mB, rng, kind) with kind in
       {'place','two'} and sizes in {(1,3),(3,1),(3,3),(3,2),(2,3)}.
       Each side is an m x m block over F_5[G_side] (G_A = <i>, G_B = <j>):
         * place side  = craft_place_side / craft_two_place: column 0 is
           (delta_e, 0, ..., 0) (single nonzero entry at (0,0)); row 0 is
           (delta_e, unit, ..., unit); the lower-right minor is solved so
           det = 1 - E[psi] (or (1-E[p1])(1-E[p2])); all other entries are
           random units (rv_unit).
         * unit side    = craft_unit_side: same column-0/row-0 pattern with
           det = delta_e (trivial factor code, d = inf).
         * m = 1 side   = [delta_e].
  (A2) Selected rows/columns of H_Z: k = 0, i.e. the row (j=0, t=0, g=e);
       its two nonzero columns are the A-side column (j=0, r=0, g=e) at
       physical index 0 and the B-side column (u=0, t=0, g=e) at physical
       index 8*nA*mB.
  (A3) Scalar coefficient: lambda = 1 exactly (entries 1 and 1).
  (A4) Physical coordinate ordering: A-part columns (j*mB + r)*8 + gi,
       then B-part 8*nA*mB + (u*nB + t)*8 + gi; H_Z rows (j*nB + t)*8 + gi;
       gi = MY_IDX[g] with MYP_ELEMS[0] = e (verified below); my_lab returns
       (reg, a-slot, b-slot, gi) per coordinate.
  (A5) Support set I: build_I(c, lab, mA, mB, 5) of the Task 17/24/25
       construction -- I_A = {(a1, pa)} hit by c's reg-0 support,
       I_B = {(a2, qa)} hit by c's reg-1 support; physical I contains every
       column whose (slot, coset) matches (free remaining coordinates).
  (A6) Construction of c: eval_instance takes HX = def210(A,B,q) and sets
       c = min_scalar_weight(HX, q, cap) -- the exact MITM minimum scalar
       weight vector in ker HX with cap = min(5, d0//2 - 1) >= 2 in the
       eligible family (t23 lines 285-404, 405-430).  The MITM scans
       w = 1 first (zero column), then w = 2 with q_ ascending, b
       ascending, looking up key(-b*col_q_) in the singles dict (last
       writer wins, p ascending).
""")

# coordinate-convention assertions
check('A.1 coordinate conventions: MYP_ELEMS[0] = e, G_A[0] = G_B[0] = e',
      tuple(MYP_ELEMS[0]) == (0, 0) and int(G_A[0]) == 0 and int(G_B[0]) == 0
      and int(MY_IDX[MYP_ELEMS[0]]) == 0,
      'MYP_ELEMS[0]=%s G_A[0]=%s G_B[0]=%s' %
      (tuple(MYP_ELEMS[0]), int(G_A[0]), int(G_B[0])))
check('A.2 Task 23 construction functions present (crafts, MITM, build_I)',
      all(callable(x) for x in (craft_place_side, craft_two_place,
                                craft_unit_side, make_cross_craft,
                                min_scalar_weight, mitm_min_weight))
      and callable(my_build_I) and callable(my_def210),
      't23 + t24/t25 machinery loaded')


def craft_pattern_ok(A, B):
    """Column-0 / row-0 zero pattern of both crafts (A1), any draw."""
    for M in (A, B):
        m = M.shape[0]
        # entry (0,0) must be the delta vector: one nonzero entry, equal 1
        e00 = M[0, 0] % Q5
        if np.count_nonzero(e00) != 1 or int(e00.max()) != 1:
            return False
        if m > 1:
            if np.any(M[1:, 0] % Q5):          # column 0: rows >=1 vanish
                return False
            for c in range(1, m):              # row 0: units != 0
                if not (M[0, c] % Q5).any():
                    return False
    return True


# ===========================================================================
# PART B/C/D/E -- one audit pass over an instance (all symbolic checks)
# ===========================================================================
AUDIT = []


def audit(tag_, A, B, cohort, d0=None):
    """Run Parts B-D checks for one instance; append a record; return rec."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    nA, nB = mA, mB                          # square crafts in this family
    ok_pat = craft_pattern_ok(A, B)

    # independent rebuild of Def 2.10 (fresh path) + audited builder
    HXf, HZf = fresh_def210(A, B, Q5)
    HXa, HZa = my_def210(A, B, Q5)
    b_eq = np.array_equal(HXf, HXa % Q5) and np.array_equal(HZf, HZa % Q5)
    css = not ((HXf @ HZf.T) % Q5).any()

    # ---- B.2 symbolic formula for HZ row k=0 -----------------------------
    expect = np.zeros(HZf.shape[1], dtype=np.int64)
    expect[0] = 1
    expect[8 * nA * mB] = 1                  # B-side column (u=0,t=0,g=e)
    row0 = HZf[0] % Q5
    b_row = np.array_equal(row0, expect)

    # ---- A.6/B.3: recipe's c = MITM minimum-weight vector ----------------
    cap5 = min_scalar_weight(HXf, Q5, 5)
    w5, c5 = cap5
    c_is_row = bool(c5 is not None
                    and np.array_equal(c5 % Q5, row0))
    recipe_same = True
    if d0 is not None and np.isfinite(d0) and d0 >= 6:
        cap_r = min(5, int(d0) // 2 - 1)
        if cap_r >= 1:
            w_r, c_r = min_scalar_weight(HXf, Q5, cap_r)
            recipe_same = bool(c_r is not None
                               and np.array_equal(c_r % Q5, c5 % Q5))

    # ---- B.4 writer-set lemma: cols proportional to col_0 = {0, B} ------
    cols = [HXf[:, p] % Q5 for p in range(HXf.shape[1])]
    c0 = cols[0]
    writers = []
    for p in range(len(cols)):
        for a in range(1, Q5):
            if not ((a * cols[p] + c0) % Q5).any():
                writers.append(p)
                break
    b_writers = writers == [0, 8 * nA * mB]

    # ---- B.5 no zero columns of HX (w = 1 impossible) -------------------
    b_nozero = all(cols[p].any() for p in range(len(cols)))

    # ---- B.6 MITM singles-dict mechanics at q_ = 0, b = 1 ---------------
    single = {}
    for p in range(len(cols)):
        for a in range(1, Q5):
            single[tuple(int(x) for x in (a * cols[p]) % Q5)] = (p, a)
    key_m = tuple(int(x) for x in ((-c0) % Q5))
    hit = single.get(key_m)
    b_mech = hit is not None and hit[0] == 8 * nA * mB and hit[1] == 1

    # ---- C: support containment supp(HZ[0,:]) subset I -------------------
    lab = my_lab(mA, mB, nA, nB)
    if c5 is None:
        IA, IB, I = my_build_I(np.zeros(HXf.shape[1], dtype=np.int64),
                               lab, mA, mB, Q5)
    else:
        IA, IB, I = my_build_I(c5 % Q5, lab, mA, mB, Q5)
    Iset = set(int(x) for x in I)
    supp_row0 = set(int(x) for x in np.nonzero(row0)[0])
    c_supp = supp_row0 <= Iset
    # explicit coordinate check: index 0 is reg0 (j=0, pa=0), index
    # 8*nA*mB is reg1 (t=0, qa=0), both at gi = e
    lab0 = tuple(lab[0])
    labB = tuple(lab[8 * nA * mB])
    pa0, qa0, hh0 = ABH[ELEMS[lab0[3]]]
    paB, qaB, hhB = ABH[ELEMS[labB[3]]]
    c_coords = (lab0[0] == 0 and lab0[1] == 0 and pa0 == 0
                and labB[0] == 1 and labB[2] == 0 and qaB == 0
                and hh0 == 0 and hhB == 0
                and 0 in Iset and (8 * nA * mB) in Iset)

    # ---- D: zero-extension via T27 A.1 (constructive y = e_0) -----------
    Ic = [p for p in range(HZf.shape[1]) if p not in Iset]
    y = np.zeros(HZf.shape[0], dtype=np.int64)
    y[0] = 1
    S_ok = bool(not np.any((HZf[:, I].T @ y - (c5 % Q5 if c5 is not None
                                                else expect)[I]) % Q5))
    K_ok = bool(not Ic or not np.any((HZf.T @ y)[Ic] % Q5))
    # canonical restricted certificate (T27 path) extends: y0 in K
    y0 = my_solve(HZf[:, I].T, (c5 % Q5 if c5 is not None else expect)[I], Q5)
    y0_ok = bool(y0 is not None
                 and not np.any((HZf[:, I].T @ y0
                                 - (c5 % Q5 if c5 is not None else expect)[I])
                                % Q5)
                 and (not Ic or not np.any((HZf.T @ y0)[Ic] % Q5)))
    # independent full-system membership (rank path)
    full_ok = (my_rank(HZf, Q5)
               == my_rank(np.vstack([HZf, (c5 if c5 is not None
                                           else expect).reshape(1, -1)]),
                          Q5))

    rec = dict(tag=tag_, cohort=cohort, dims=(mA, nA, mB, nB),
               d0=d0, pattern=ok_pat, fresh_eq=b_eq, css=css,
               row0=b_row, c_is_row=c_is_row, recipe_same=recipe_same,
               writers=b_writers, nozero=b_nozero, mech=b_mech,
               supp_I=c_supp, coords=c_coords, S=S_ok, K=K_ok,
               y0=y0_ok, full=full_ok,
               w=int(w5) if w5 is not None else None,
               supp=sorted(supp_row0), I=len(I))
    AUDIT.append(rec)
    return rec


def cohort_checks(name, recs, n_expected=None):
    """Aggregate Part B-D checks over a cohort."""
    n = len(recs)
    check('%s: instances audited' % name, n_expected is None or n == n_expected,
          'got %d' % n)
    for key, label in [('pattern', 'craft zero-pattern (A1)'),
                       ('fresh_eq', 'fresh Def 2.10 == audited builder (B.1)'),
                       ('css', 'fresh matrices satisfy CSS'),
                       ('row0', 'HZ[0,:] = e_0 + e_{8 nA mB} (B.2 formula)'),
                       ('c_is_row', 'recipe c == HZ[0,:] exactly, lambda=1 (B.3)'),
                       ('recipe_same', 'recipe cap == cap-5 search (B.3)'),
                       ('writers', 'proportional-to-col_0 set = {0, 8nAmB} (B.4)'),
                       ('nozero', 'no zero column of HX (B.5)'),
                       ('mech', 'MITM singles dict: writer = (8nAmB, 1) (B.6)'),
                       ('supp_I', 'supp(HZ[0,:]) subset I (C.1)'),
                       ('coords', 'I-coordinate derivation (j=0,pa=0)/(t=0,qa=0) (C.2)'),
                       ('S', 'y=e_0 solves restricted block (D)'),
                       ('K', 'y=e_0 in K (D)'),
                       ('y0', 'canonical restricted certificate in K (D)'),
                       ('full', 'full-system rank membership (D)')]:
        bad = [r['tag'] for r in recs if not r[key]]
        check('%s: %s' % (name, label), not bad,
              '%d/%d failed%s' % (len(bad), n,
                                  ('; e.g. ' + ', '.join(bad[:3])) if bad
                                  else ''))
    ws = set(r['w'] for r in recs)
    sup = set(tuple(r['supp']) for r in recs)
    print('  [%s] summary: n=%d weights=%s supports=%s' %
          (name, n, sorted(x for x in ws if x is not None),
           sorted(sup)[:4]))


# ===========================================================================
# PART E -- cohorts: 13 T23 + 69 T25-fresh + 30 T26-fresh + >=30 T28-fresh
# ===========================================================================
print('\n' + '=' * 72)
print('PART E -- independent verification cohorts')
print('=' * 72)

PAIRS_X = [(1, 3), (3, 1), (3, 3), (3, 2), (2, 3),
           (1, 3), (3, 1), (3, 3), (3, 2), (2, 3)]
PAIRS_Y = [(1, 3), (3, 1), (3, 3), (3, 2)]

# --- E.1: the 13 original Task 23 examples (seed 2301) --------------------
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
    E1.append(audit(tg, A_, B_, 'E1-T23', int(d0_)))
cohort_checks('E.1 (13 T23 examples, seed 2301)', E1, 13)

# --- E.2: the 112 Task 27 audited examples (exact t27 loops) -------------
E2 = []
_n2 = 0
for _seed in range(2511, 2516):
    _rg = np.random.default_rng(_seed)
    _cands = []
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
            _cands.append(('T25F1(%d,%d)#s%d' % (mm, nn, _seed), A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
            _cands.append(('T25F2(%d,%d)#s%d' % (mm, nn, _seed), A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (nm, A_, B_, mm, nn) in _cands:
        d_ = my_factor_ds(A_, B_, Q5)
        d0_ = d_[4]
        if d0_ is None or d0_ < 6:
            continue
        HX_, _HZ_ = my_def210(A_, B_, Q5)
        cap_ = d0_ // 2 - 1
        w_, c_ = min_scalar_weight(HX_, Q5, min(5, cap_))
        if c_ is None or w_ is None or not (w_ < d0_ // 2):
            continue
        E2.append(audit(nm, A_, B_, 'E2-T25', d0_))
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
            continue                           # T26 analyzed the first 30
        E2.append(audit(nm, A_, B_, 'E3-T26', int(d0_)))
        _n3 += 1
check('E.2 cohort 3: the 30 T26 fresh analyzed (seeds 2601-2605, '
      'first 30 eligible)', _n3 == 30,
      'got %d (eligible total %d)' % (_n3, _n3c))
check('E.2 total audited from Task 27 = 112 (13 + 69 + 30)',
      len(E1) + len(E2) == 112, 'got %d' % (len(E1) + len(E2)))
cohort_checks('E.2 (all 99 non-T23 of the 112)', E2)

# --- E.3: at least 30 fresh admissible parameter choices (seeds 2801+) ---
E3 = []
_n_cand = 0
for _seed in range(2801, 2811):
    _rg = np.random.default_rng(_seed)
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
        except Exception:                      # noqa: BLE001
            continue
        _n_cand += 1
        E3.append(audit('F1-(%d,%d)#s%d' % (mm, nn, _seed), A_, B_,
                        'E4-fresh', None))
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
        except Exception:                      # noqa: BLE001
            continue
        _n_cand += 1
        E3.append(audit('F2-(%d,%d)#s%d' % (mm, nn, _seed), A_, B_,
                        'E4-fresh', None))
check('E.3 fresh cohort has at least 30 admissible parameter choices',
      len(E3) >= 30, 'got %d (candidates attempted %d)' % (len(E3), _n_cand))
cohort_checks('E.3 (fresh seeds 2801-2810)', E3)

# --- overall aggregate ----------------------------------------------------
_ALL = E1 + E2 + E3
check('E.4 every audited instance (13 + 99 + fresh) has c = HZ[0,:] exactly',
      all(r['c_is_row'] for r in _ALL),
      '%d/%d' % (sum(r['c_is_row'] for r in _ALL), len(_ALL)))
check('E.5 every audited instance: fresh Def 2.10 rebuild == audited builder',
      all(r['fresh_eq'] for r in _ALL),
      '%d/%d' % (sum(r['fresh_eq'] for r in _ALL), len(_ALL)))
check('E.6 every audited instance: supp(HZ[0,:]) subset I and both '
      'certificates extend (S n K)',
      all(r['supp_I'] and r['S'] and r['K'] and r['y0'] for r in _ALL),
      '%d/%d' % (sum(r['supp_I'] and r['S'] and r['K'] and r['y0']
                     for r in _ALL), len(_ALL)))
print('  [E] total instances audited: %d (13 T23 + 99 T27 + %d fresh)'
      % (len(_ALL), len(E3)))

# ===========================================================================
# PART D -- theorem statement (symbolic; no counterexample branch)
# ===========================================================================
print('\n' + '=' * 72)
print('PART D -- construction-specific zero-extension theorem')
print('=' * 72)
print("""
  THEOREM D.1 (proved symbolically in the report; verified below on every
  audited instance).  Let q = 5, G = Q8, G_A = <i>, G_B = <j>, and let
  (A, B) be any output of make_cross_craft for any admissible sizes
  (mA, mB in {1,2,3} with the T23 place/two/unit recipes) and ANY random
  draw.  Let HX, HZ be the Def 2.10 matrices and let c be the vector
  returned by min_scalar_weight(HX, 5, cap) for any cap >= 2 (in
  particular the Task 23 recipe cap = min(5, d0//2 - 1) >= 2 whenever
  d0 >= 6).  Then

      c = HZ[0, :]  (exactly: lambda = 1, k = 0),

  hence c in rowspace(HZ); with I = build_I(c, ...), supp(c) subset I, so
  y = e_0 satisfies HZ[:,I]^T y = c[I] and HZ[:,I^c]^T y = 0, i.e.
  e_0 in S n K, and by Task 27 Theorem A.1 the restricted certificate
  extends to a full certificate.  Proof obligations discharged
  symbolically (report Part B): no zero column of HX (w = 1 unreachable);
  the only columns of HX proportional to col_0 are col_0 and col_{8nAmB}
  (craft column-0 pattern + delta entries); the MITM singles-dict lookup
  at q_ = 0, b = 1 therefore returns e_0 + e_{8nAmB} before any other
  pair; Def 2.10 evaluation of HZ row (j=0,t=0,g=e) gives the same vector.
  No coordinate permutation or sign change is needed (identity is exact).
  Counterexample branch: NONE -- the identity holds for every instance
  checked (all cohorts above), matching the symbolic proof.
""")

# ===========================================================================
# PART F -- correct the Task 27 report
# ===========================================================================
print('=' * 72)
print('PART F -- Task 27 report correction')
print('=' * 72)
_r = open('T27_MATHEMATICAL_REPORT.md').read()
check('F.1 corrected report states c not-in rowspace(H_Z) for the '
      'A.2 example',
      'c ∉ rowspace(H_Z)' in _r and 'c = (1,0) = 1·H_Z[0,:] ∈ rowspace(H_Z)'
      not in _r,
      'correction present, false sentence removed')
check('F.2 corrected report explains the example as failure of '
      'restricted -> full membership',
      'does **not** extend to a full' in _r
      or 'does not extend to a full' in _r,
      'explanation present')
print('  [F] note: the same miswording in the RESULTS_LOG S24 parenthetical '
      '("c nevertheless in\n       rowspace") is corrected by explicit note in '
      'the S25 entry (appended after\n       all checks pass); the T27 script '
      'log itself was already correct (stmt3=False).')

# ===========================================================================
print('\n' + '=' * 72)
print('checks: %d/%d OK, %d FAIL' % (TOTAL - FAIL, TOTAL, FAIL))
print('RESULT: ' + ('ALL %d CHECKS PASSED' % TOTAL if FAIL == 0
                    else '%d CHECKS FAILED' % FAIL))
print('=' * 72)
if FAIL:
    raise SystemExit(1)
