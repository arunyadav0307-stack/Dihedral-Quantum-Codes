#!/usr/bin/env python3
"""T27 — Prove the zero-extension condition for eligible Q8 low-weight
vectors.

Strictly continues Tasks 24-26: the corrected reductions are established
(T26) but restricted CSS fails, so rectangular Lemma 3.7 cannot be
applied to the restricted physical pair.  This task audits the
alternative route: the exact affine-certificate condition of Task 25.

  A  restate + prove the criterion  c in rowspace(H_Z) <=> S n K != empty
     (supp(c) subset I), with dimensions and coordinate conventions;
  B  audit every existing eligible example: the 13 T23 instances (seed
     2301), the 69 T25 fresh eligible (seeds 2511-2515), the 30 T26 fresh
     analyzed (seeds 2601-2605) -> 112 records, six fields each;
  C  candidate sufficient conditions tested SEPARATELY (support
     containment alone, H_Z[:,I^c]=0, z-stability, single-row
     certificate, ...); a proved theorem where one exists, otherwise a
     construction-specific statement;
  D  counterexample search on fresh seeds 2701-2710 (scalar Hamming
     weight, exact Def 2.10 matrices);
  E  final classification PROVED / DISPROVED / UNRESOLVED.

Exact arithmetic over F_5.  No manuscript text, no git, no theorem
claimed from finite testing, distance bound untouched unless completely
established.
"""
import ast
import itertools
import sys

import numpy as np

# ===========================================================================
# SECTION 0 -- foundations: t25's audited prefix (t17/t20/t22/t23/t24
# loaders, check/tag, exact Def 2.10 matrices, build_I, solves).
# ===========================================================================
_T25 = open('verification/t25_zero_extension_audit.py').read()
_CUT = _T25.index('# ===========================================================================\n'
                  '# PART A')
exec(compile(_T25[:_CUT], 't25prefix', 'exec'), globals())
print('\n' + '=' * 72)
print('SECTION 0 -- foundations loaded (t25 prefix: t17/t20/t22/t23/t24)')
print('=' * 72)
print('  [REPLAY] t25 prefix loaded (check/tag, my_def210, my_lab, '
      'my_build_I, my_solve, my_rank, crafts, constants)')


# ===========================================================================
# Coordinate helpers (central z-flip on column indices; z = -1)
# ===========================================================================
Z_EL = next(g for g in MYP_ELEMS if g != (0, 0) and my_mul(g, g) == (0, 0))


def zflip_idx(gi):
    return MY_IDX[my_mul(MYP_ELEMS[gi], Z_EL)]


def col_flip_vec(mA, mB, nA, nB):
    """Column flip g -> gz for the HX/HZ column layout (both halves)."""
    off = 8 * nA * mB
    f = np.empty(off + 8 * mA * nB, dtype=np.int64)
    for base, nslot in ((0, nA * mB), (off, mA * nB)):
        for i in range(8 * nslot):
            f[base + i] = base + (i - i % 8) + zflip_idx(i % 8)
    return f


# ===========================================================================
# PART A -- the exact criterion, stated and proved
# ===========================================================================
print('\n' + '=' * 72)
print('PART A -- exact affine-certificate criterion')
print('=' * 72)

print("""
A.0  COORDINATE CONVENTIONS AND DIMENSIONS.
     q = 5 (prime), F = F_q.  H_Z in F^{r x N} with
        r = 8 n_A n_B          (rows, Def 2.10; square crafts n_A=m_A,
                                n_B=m_B so r = 8 m_A m_B),
        N = 8 (n_A m_B + m_A n_B)   (columns = length of c).
     I subset [N] is the index set built by my_build_I (Thm 3.8 proof);
     c in F^N with supp(c) subset I (verified by construction, B.2).
     Row-space membership means: exists y in F^r with H_Z^T y = c
     (columns of H_Z are the coordinates of the combination).
       S = { y in F^r : H_Z[:,I]^T y = c[I] }   affine, dimension
           r - rank(H_Z[:,I]^T) when nonempty (stmt2);
       K = ker( H_Z[:,I^c]^T ) = { y in F^r : H_Z[:,I^c]^T y = 0 }
           a linear subspace of dimension r - rank(H_Z[:,I^c]^T).
     The block identity (columns split [N] = I u I^c):
       H_Z^T y = c    <=>    H_Z[:,I]^T y = c[I]  AND  H_Z[:,I^c]^T y = c[I^c].
     With supp(c) subset I we have c[I^c] = 0, so the right side reads
     "y in S AND y in K".

A.1  THEOREM (criterion).  Assume supp(c) subset I.  Then
         c in rowspace(H_Z)    <=>    S intersect K != empty.
     PROOF.
       (=>) Let y satisfy H_Z^T y = c.  Restricting the block identity to
       I gives H_Z[:,I]^T y = c[I], so y in S; restricting to I^c gives
       H_Z[:,I^c]^T y = c[I^c] = 0 (support containment), so y in K.
       Hence y in S intersect K.
       (<=) Let y in S intersect K.  Then H_Z[:,I]^T y = c[I] and
       H_Z[:,I^c]^T y = 0 = c[I^c]; stacking the two blocks (the block
       identity in reverse) yields H_Z^T y = c, i.e. c in rowspace(H_Z).
       Both directions are equivalences of statements about the SAME
       vector y; dimensions match (y in F^r throughout).  QED.

A.2  WHAT THE CRITERION DOES AND DOES NOT GIVE.
       * stmt2 (S nonempty) is strictly weaker: T25 A.3's counterexample
         H_Z = [1 1], I = {0}, c = (1,0) has supp(c) subset I, S = {1}
         nonempty, but K = {0}, S intersect K = empty, and c not in
         rowspace(H_Z).  Replayed below.
       * The canonical restricted certificate y0 (free variables = 0 of
         the rref of H_Z[:,I]^T) lies in K only by accident of the
         instance -- that is instance data, not an implication (recorded
         per instance in B, never used as a proof step).
       * Therefore a successful restricted solve is NEVER treated as
         proof of full membership: full membership is recorded only via
         an independent full-system solve / rank test (B, items 4 and 6).""")

# A.2 replay of the T25 A.3 counterexample (criterion is not implied by
# supp-containment + stmt2 alone)
Hce = np.array([[1, 1]], dtype=np.int64)
cce = np.array([1, 0], dtype=np.int64)
Ice = [0]
Ic_ce = [1]
r_stmt3 = my_rank(Hce, 5) == my_rank(np.vstack([Hce, cce.reshape(1, -1)]), 5)
r_stmt2 = (my_rank(Hce[:, Ice], 5)
           == my_rank(np.vstack([Hce[:, Ice], cce[Ice].reshape(1, -1)]), 5))
S_ce = [yy for yy in range(5) if (yy * 1 - 1) % 5 == 0]      # S = {1}
K_ce = [yy for yy in range(5) if (yy * 1) % 5 == 0]          # K = {0}
sk_ce = any(yy in K_ce for yy in S_ce)
tag('INDEP', 'A.2 T25 A.3 replay: supp subset I=%s stmt2(S nonempty)=%s '
    'S n K nonempty=%s stmt3=%s (S=%s K=%s)'
    % (True, bool(S_ce), sk_ce, r_stmt3, S_ce, K_ce))
check('A.2 criterion sanity: support containment + stmt2 do NOT imply '
      'stmt3 (exact counterexample; S n K empty while S nonempty)',
      (not sk_ce) and (not r_stmt3) and bool(S_ce))


# ===========================================================================
# Instance audit (the six required records)
# ===========================================================================
def single_row_certificate(HZ, c, q):
    """Return (row_index, lambda) if c = lambda * H_Z[row, :] , else None."""
    for k in range(HZ.shape[0]):
        row = HZ[k]
        nz = np.nonzero(row)[0]
        if len(nz) == 0:
            continue
        lam = (int(c[nz[0]]) * pow(int(row[nz[0]]), -1, q)) % q
        if lam and np.array_equal((lam * row) % q, c % q):
            return k, lam
    return None


def audit_instance(tag_, A, B, mA, mB, d0, w, c, cohort):
    """Full T27 audit record for one eligible instance. Returns a dict."""
    nA, nB = mA, mB                       # square crafts (T22/T23 recipes)
    HX, HZ = my_def210(A, B, Q5)
    lab = my_lab(mA, mB, nA, nB)
    IA, IB, I = my_build_I(c, lab, mA, mB, Q5)
    Iset = set(int(p) for p in I)
    supp = set(int(p) for p in np.nonzero(c)[0])
    N = HZ.shape[1]
    Ic = [p for p in range(N) if p not in Iset]

    # (3) S nonempty: canonical restricted solve
    y0 = my_solve(HZ[:, I].T, c[I], Q5)
    s_ne = bool(y0 is not None
                and not np.any((HZ[:, I].T @ y0 - c[I]) % Q5))
    # (5) canonical restricted certificate in K (constructive S n K member)
    y0_in_K = bool(s_ne and not np.any((HZ.T @ y0)[Ic] % Q5)) if Ic \
        else bool(s_ne)
    # (4) S n K nonempty via the stacked rank test (independent path:
    #     consistency of H_Z^T y = c computed by rank, not by solve)
    Msys = HZ.T
    rank_ok = (my_rank(Msys, Q5)
               == my_rank(np.hstack([Msys, c.reshape(-1, 1)]), Q5))
    # (6) full-system row-space solve (independent confirmation)
    y1 = my_solve(HZ.T, c, Q5)
    full_ok = bool(y1 is not None and not np.any((HZ.T @ y1 - c) % Q5))

    # candidate conditions of Part C (recorded separately)
    supp_in_I = supp <= Iset
    flip = col_flip_vec(mA, mB, nA, nB)
    I_zstable = all(int(flip[p]) in Iset for p in I)
    hz_i_zero = bool(np.all(HZ[:, Ic] % Q5 == 0)) if Ic else True
    single = single_row_certificate(HZ, c, Q5)
    c_zinv = all(int(c[int(flip[p])]) == int(c[p]) for p in range(N))
    w_H = int(np.count_nonzero(c % Q5))

    if d0 is None:
        d0_v = None
    elif np.isfinite(d0):
        d0_v = int(d0)
    else:
        d0_v = float(d0)                       # inf (class-2 recipe)
    rec = {'tag': tag_, 'cohort': cohort, 'q': 5,
           'dims': (mA, nA, mB, nB), 'd0': d0_v,
           'w': w_H, 'supp': sorted(supp), 'I': len(I),
           'S_ne': s_ne, 'SK_ne': rank_ok, 'y0_in_K': y0_in_K,
           'full': full_ok, 'supp_in_I': supp_in_I,
           'I_zstable': I_zstable, 'hz_i_zero': hz_i_zero,
           'single': single, 'c_zinv': c_zinv,
           'rank_HZ_I': my_rank(HZ[:, I], Q5), 'r': HZ.shape[0],
           'N': N}
    # consistency: the three paths must agree on full membership
    rec['paths_agree'] = (rank_ok == full_ok)
    # constructive theorem check wherever the single-row antecedent holds:
    # y = lambda e_k must solve BOTH blocks
    if single is not None and supp_in_I:
        k, lam = single
        y = np.zeros(rec['r'], dtype=np.int64)
        y[k] = lam
        rec['single_implies_SK'] = bool(
            not np.any((HZ[:, I].T @ y - c[I]) % Q5)
            and (not Ic or not np.any((HZ[:, Ic].T @ y) % Q5)))
    else:
        rec['single_implies_SK'] = None
    return rec


def emit(rec):
    tag('B', '%s cohort=%s dims(q,mA,nA,mB,nB)=(%d,%d,%d,%d,%d) d0=%s '
        'w=%d supp=%s |I|=%d rankHZ_I=%d/%d S=%s SxCapK=%s y0inK=%s '
        'full=%s agree=%s supp<=I=%s zstab=%s HZ[Ic]=0:%s single=%s '
        'czinv=%s'
        % (rec['tag'], rec['cohort'], rec['q'], *rec['dims'], rec['d0'],
           rec['w'], rec['supp'], rec['I'], rec['rank_HZ_I'], rec['r'],
           rec['S_ne'], rec['SK_ne'], rec['y0_in_K'], rec['full'],
           rec['paths_agree'], rec['supp_in_I'], rec['I_zstable'],
           rec['hz_i_zero'], rec['single'], rec['c_zinv']))


# ===========================================================================
# PART B -- audit all existing eligible examples (3 cohorts, 112 total)
# ===========================================================================
print('\n' + '=' * 72)
print('PART B -- audit of all existing eligible examples')
print('=' * 72)

RECORDS = []

# --- cohort 1: the 13 T23 examples (seed 2301, t25 B.0 replay) ---------
PAIRS_X = [(1, 3), (3, 1), (3, 3), (3, 2), (2, 3),
           (1, 3), (3, 1), (3, 3), (3, 2), (2, 3)]
PAIRS_Y = [(1, 3), (3, 1), (3, 3), (3, 2)]
_rng = np.random.default_rng(2301)
_c1 = []
for _k, (mA, mB) in enumerate(PAIRS_X):
    A_, B_, _info = make_cross_craft(mA, mB, _rng, kind='place')
    _c1.append(('X-(%d,%d)#%d' % (mA, mB, _k), A_, B_, mA, mB))
for _k, (mA, mB) in enumerate(PAIRS_Y):
    A_, B_, _info = make_cross_craft(mA, mB, _rng, kind='two')
    _c1.append(('Y-(%d,%d)#%d' % (mA, mB, _k), A_, B_, mA, mB))
_n1 = 0
for (tg, A_, B_, mA, mB) in _c1:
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
    rec = audit_instance(tg, A_, B_, mA, mB, d0_, w_, c_, 'T23-13')
    RECORDS.append(rec)
    _n1 += 1
check('B.1 cohort 1: exactly the 13 T23 examples replayed (seed 2301)',
      _n1 == 13, 'got %d' % _n1)

# --- cohort 2: the 69 T25 fresh eligible (seeds 2511-2515, exact t25
#     E.2 eligibility loop) ---------------------------------------------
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
            continue                           # regime: w < floor(d0/2)
        HX_, _HZ_ = my_def210(A_, B_, Q5)
        cap_ = d0_ // 2 - 1
        w_, c_ = min_scalar_weight(HX_, Q5, min(5, cap_))
        if c_ is None or w_ is None or not (w_ < d0_ // 2):
            continue
        rec = audit_instance(nm, A_, B_, mm, nn, d0_, w_, c_, 'T25-69')
        RECORDS.append(rec)
        _n2 += 1
check('B.2 cohort 2: exactly the 69 T25 fresh eligible instances '
      'reproduced (seeds 2511-2515)', _n2 == 69, 'got %d' % _n2)

# --- cohort 3: the 30 T26 fresh analyzed (seeds 2601-2605, exact t26
#     E.2 eligibility, first 30 eligible) --------------------------------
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
        rec = audit_instance(nm, A_, B_, mm, nn, d0_, w_, c_, 'T26-30')
        RECORDS.append(rec)
        _n3 += 1
check('B.3 cohort 3: the 30 T26 fresh analyzed instances reproduced '
      '(seeds 2601-2605, first 30 eligible)', _n3 == 30,
      'eligible=%d analyzed=%d' % (_n3c, _n3))

# --- emit every record (six items each) --------------------------------
print('\n-- B.4 per-instance records (112 rows: six required fields + '
      'candidate conditions) --')
for rec in RECORDS:
    emit(rec)

_n_all = len(RECORDS)
_ag = {
    'S_ne': sum(1 for r in RECORDS if r['S_ne']),
    'SK_ne': sum(1 for r in RECORDS if r['SK_ne']),
    'y0': sum(1 for r in RECORDS if r['y0_in_K']),
    'full': sum(1 for r in RECORDS if r['full']),
    'agree': sum(1 for r in RECORDS if r['paths_agree']),
    'supp': sum(1 for r in RECORDS if r['supp_in_I']),
    'zst': sum(1 for r in RECORDS if r['I_zstable']),
    'hz0': sum(1 for r in RECORDS if r['hz_i_zero']),
    'single': sum(1 for r in RECORDS if r['single'] is not None),
    'czinv': sum(1 for r in RECORDS if r['c_zinv']),
    'single_thm': sum(1 for r in RECORDS if r['single_implies_SK']),
}
tag('SUMMARY', 'B.5 aggregates over %d instances: stmt2(S)=%d  SxCapK=%d  '
    'y0inK=%d  full=%d  paths-agree=%d  supp<=I=%d  I-z-stable=%d  '
    'HZ[Ic]=0:%d  single-row=%d  c-z-invariant=%d  single-thm-ok=%d'
    % (_n_all, _ag['S_ne'], _ag['SK_ne'], _ag['y0'], _ag['full'],
       _ag['agree'], _ag['supp'], _ag['zst'], _ag['hz0'], _ag['single'],
       _ag['czinv'], _ag['single_thm']))

check('B.6 support containment supp(c) subset I holds on all %d '
      'instances (build_I by construction)' % _n_all,
      _ag['supp'] == _n_all, '%d/%d' % (_ag['supp'], _n_all))
check('B.7 stmt2 (S nonempty) on all %d instances -- recorded, NEVER '
      'used as proof of full membership' % _n_all,
      _ag['S_ne'] == _n_all, '%d/%d' % (_ag['S_ne'], _n_all))
check('B.8 S n K nonempty (= full membership by Theorem A.1) on all %d '
      'instances' % _n_all, _ag['SK_ne'] == _n_all,
      '%d/%d' % (_ag['SK_ne'], _n_all))
check('B.9 the three membership paths (stacked rank test, full-system '
      'solve) agree on all %d instances' % _n_all,
      _ag['agree'] == _n_all, '%d/%d' % (_ag['agree'], _n_all))
check('B.10 full-system row-space solve independently confirms '
      'c in rowspace(H_Z) on all %d instances' % _n_all,
      _ag['full'] == _n_all, '%d/%d' % (_ag['full'], _n_all))

# ===========================================================================
# PART C -- candidate sufficient conditions, tested SEPARATELY
# ===========================================================================
print('\n' + '=' * 72)
print('PART C -- candidate sufficient conditions (tested separately)')
print('=' * 72)

print("""
C.1  SUPPORT CONTAINMENT ALONE (supp(c) subset I): INSUFFICIENT.
     Exact counterexample (T25 A.3, replayed in A.2): H_Z = [1 1],
     I = {0}, c = (1, 0): supp subset I, S = {1} nonempty, K = {0},
     S n K empty, c not in rowspace(H_Z).  DISPROVED as a condition.

C.2  THE TRIVIAL STRUCTURAL CONDITION H_Z[:, I^c] = 0 (every row
     supported inside I): sufficient trivially (every representative then
     has zero leakage), but measured below -- it fails wherever the
     leakage question is interesting.  Recorded per instance.

C.3  Z-STABILITY OF I: automatic for the Thm 3.8 index set (the ABH
     coordinates pa, qa are invariant under g -> gz and build_I tests
     only pa/qa; T26 A.3).  Since it holds on 100% of instances it
     cannot discriminate successes from failures -- it is NOT sufficient
     by itself (it is compatible with both outcomes of the criterion);
     whether z-stability + stmt2 + supp-containment implies stmt3 is
     exactly the content of the Part D search (UNRESOLVED unless a
     general proof appears).

C.4  SINGLE-ROW CERTIFICATE (candidate sufficient condition):
         (a) c = lambda * H_Z[k, :] for some row k and lambda != 0,
         (b) supp(c) subset I.
     THEOREM (PROVED, arbitrary matrices over any field): (a)+(b)
     => S n K != empty, hence c in rowspace(H_Z).
     PROOF: (a) gives H_Z[:,I]^T (lambda e_k) = lambda H_Z[k,I]^T = c[I]
     and H_Z[:,I^c]^T (lambda e_k) = lambda H_Z[k,I^c]^T = c[I^c]/1 = 0
     by (b) (since c[I^c] = 0 and c = lambda H_Z[k,.]).  Thus
     lambda e_k in S n K.  QED.
     The antecedent (a) is construction-specific evidence (verified
     below), not a general fact about admissible matrices.

C.5  CANONICAL y0 IN K: instance data (recorded in B), never used as a
     proof step; it implies S n K constructively but need not hold.""")

# C.2: the trivial condition fails on the main instance (and is rare)
_main = next(r for r in RECORDS if r['tag'] == 'X-(1,3)#0')
check('C.2 the trivial structural condition H_Z[:,I^c] = 0 fails on the '
      'main instance X-(1,3)#0 (recorded on all %d)' % _n_all,
      not _main['hz_i_zero'], 'hz_i_zero=%s' % _main['hz_i_zero'])
tag('C', 'C.2 H_Z[:,I^c] = 0 holds on %d/%d instances' % (_ag['hz0'],
                                                           _n_all))
# C.3: z-stability is universal in the sample (non-discriminating)
check('C.3 z-stability of I holds on all %d instances (automatic -- '
      'therefore non-discriminating, not a sufficient explanation by '
      'itself)' % _n_all, _ag['zst'] == _n_all,
      '%d/%d' % (_ag['zst'], _n1 + _n2 + _n3))
# C.4: the theorem's antecedent holds on the T23 cohort (T24's |supp y|=1
# evidence) and the constructive consequence verifies wherever it holds
_co1 = [r for r in RECORDS if r['cohort'] == 'T23-13']
check('C.4a single-row certificate c = lambda H_Z[k,.] holds on all 13 '
      'T23 examples (T24 |supp y|=1 evidence)',
      len(_co1) == 13 and all(r['single'] is not None for r in _co1),
      [r['single'] for r in _co1])
check('C.4b wherever the single-row antecedent holds, lambda e_k really '
      'solves BOTH blocks (Theorem C.4 constructive verification)',
      all(r['single_implies_SK'] for r in RECORDS
          if r['single_implies_SK'] is not None)
      and any(r['single_implies_SK'] for r in RECORDS),
      '%d instances' % _ag['single_thm'])
tag('C', 'C.4 single-row certificate holds on %d/%d instances; canonical '
    'y0 in K on %d/%d; c z-invariant on %d/%d'
    % (_ag['single'], _n_all, _ag['y0'], _n_all, _ag['czinv'], _n_all))

# ===========================================================================
# PART D -- counterexample search (fresh seeds 2701-2710)
# ===========================================================================
print('\n' + '=' * 72)
print('PART D -- counterexample search (fresh seeds 2701-2710)')
print('=' * 72)
print("""
D.1  TARGET: an admissible Q8 instance with finite d0, scalar
     w_H(c) < floor(d0/2), c in ker H_X (min_scalar_weight searches
     ker H_X exactly), supp(c) subset I, c[I] in rowspace(H_Z[:,I]),
     but c NOT in rowspace(H_Z).  Scalar Hamming weight convention;
     matrices exactly from Def 2.10 (my_def210).  Note: such an object
     would be a nontrivial logical X below floor(d0/2) -- i.e. it would
     ALSO contradict the distance bound -- so absence is reported as
     evidence only, never as a proof of the bound.""")

D_RECORDS = []
_n_cand = 0
_n_elig = 0
_ceX = []          # full package: stmt2 + supp<=I + not stmt3
_ce_plain = []     # any stmt3 failure at w < floor(d0/2)
_n_w3 = 0
for _seed in range(2701, 2711):
    _rg = np.random.default_rng(_seed)
    _cands = []
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
            _cands.append(('D1(%d,%d)#s%d' % (mm, nn, _seed),
                           A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
            _cands.append(('D2(%d,%d)#s%d' % (mm, nn, _seed),
                           A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (nm, A_, B_, mm, nn) in _cands:
        _n_cand += 1
        d_ = my_factor_ds(A_, B_, Q5)
        d0_ = d_[4]
        if d0_ is None or not np.isfinite(d0_):
            continue
        cap_ = max(0, d0_ // 2 - 1)
        if cap_ < 1:
            continue
        HX_, HZ_ = my_def210(A_, B_, Q5)
        w_, c_ = min_scalar_weight(HX_, Q5, min(5, cap_))
        if c_ is None or w_ is None or not (w_ < d0_ // 2):
            continue
        _n_elig += 1
        if w_ >= 3:
            _n_w3 += 1
        rec = audit_instance(nm, A_, B_, mm, nn, d0_, w_, c_, 'D-fresh')
        D_RECORDS.append(rec)
        if rec['S_ne'] and rec['supp_in_I'] and not rec['full']:
            _ceX.append(rec)
        if not rec['full']:
            _ce_plain.append(rec)
        tag('D', '%s d0=%s w=%d |I|=%d S=%s full=%s single=%s'
            % (nm, rec['d0'], rec['w'], rec['I'], rec['S_ne'],
               rec['full'], rec['single']))

tag('SUMMARY', 'D.2 search scope: 10 seeds (2701-2710) x 14 recipes = '
    '%d candidates, %d eligible (finite d0, scalar w < floor(d0/2), '
    'c in ker H_X); w>=3 eligible: %d; stmt2+supp-package counterexamples: '
    '%d; plain stmt3 failures: %d'
    % (_n_cand, _n_elig, _n_w3, len(_ceX), len(_ce_plain)))
check('D.3 counterexample search ran with a positive scope (>= 60 '
      'eligible instances audited)', _n_elig >= 60, 'eligible=%d'
      % _n_elig)
check('D.4 NO counterexample in scope: every searched eligible instance '
      'has supp(c) subset I, stmt2 true, and c in rowspace(H_Z) '
      '(absence is evidence ONLY, not a theorem)',
      len(_ceX) == 0 and len(_ce_plain) == 0
      and all(r['full'] and r['S_ne'] and r['supp_in_I']
              for r in D_RECORDS),
      'package=%d plain=%d of %d' % (len(_ceX), len(_ce_plain),
                                     len(D_RECORDS)))

# ===========================================================================
# PART E -- final mathematical decision
# ===========================================================================
print('\n' + '=' * 72)
print('PART E -- final mathematical decision')
print('=' * 72)

_n_d = len(D_RECORDS)
print("""
E.1  The affine-certificate criterion
     (c in rowspace(H_Z) <=> S n K != empty, given supp(c) subset I):
     PROVED.  Complete proof in A.1 (block identity, both directions,
     same vector y, dimensions checked); exact counterexample A.2 shows
     the hypothesis supp(c) subset I + stmt2 alone is not enough, so the
     criterion is also SHARP.  Numerically: the rank path and the
     full-system solve agree on all %d audited instances.

E.2  Zero-extension for ALL admissible Q8 instances: UNRESOLVED.
     No counterexample in %d fresh eligible instances (D) plus the %d
     audited (B), but no general proof either: a general proof would
     essentially establish the distance bound, and the only sufficient
     condition found (C.4, single-row certificate) is construction
     evidence, not a theorem about all admissible matrices.  Finite
     absence is never promoted to a theorem (standing rule).

E.3  Zero-extension for the Task 23 low-weight construction:
     UNRESOLVED as a statement about the whole construction family,
     with STRONG CONSTRUCTION-SPECIFIC EVIDENCE: the single-row
     certificate holds on %d/%d audited instances (including all 13 T23,
     matching T24's |supp y| = 1), and Theorem C.4 turns it into
     S n K != empty wherever it holds.  What is PROVED: the conditional
     theorem (single-row + supp containment => zero-extension) and the
     verification of its antecedent on every tested instance of the
     recipe.  What is missing: an algebraic proof that the recipe always
     produces a single-row c (random draws not exhaustively provable by
     testing).

E.4  A general sufficient condition for zero-extension: PROVED as a
     theorem (C.4: c proportional to one row of H_Z with support inside
     I suffices -- exact proof, arbitrary matrices), but whether this
     condition -- or any structural condition from the Q8 subgroup
     setup (centrality of z, z-stability of I) -- holds for ALL
     admissible instances is UNRESOLVED (z-stability is automatic and
     therefore non-discriminating; support containment alone is
     DISPROVED by A.2).

E.5  The Q8 distance bound D >= floor(d0/2): NEITHER PROVED NOR
     DISPROVED.  Its zero-extension step now rests on E.2/E.3
     (unresolved); no counterexample was found, but by D.1 a
     counterexample would have contradicted the bound, so the absence of
     one is evidence for, not proof of, the bound.  Every logical
     implication in the proof chain is NOT yet established (restricted
     CSS fails, T26; zero-extension general case open), so no claim is
     made either way.""" % (_n_all, _n_elig, _n_all, _ag['single'],
                            _n_all))

# ===========================================================================
print('\n' + '=' * 72)
print('checks: %d/%d OK, %d FAIL' % (TOTAL - FAIL, TOTAL, FAIL))
if FAIL:
    print('RESULT: %d CHECKS FAILED' % FAIL)
    sys.exit(1)
print('RESULT: ALL %d CHECKS PASSED' % TOTAL)
print('=' * 72)
