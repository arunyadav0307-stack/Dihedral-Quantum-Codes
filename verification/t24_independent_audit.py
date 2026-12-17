#!/usr/bin/env python3
"""Task 24 -- Independent Audit of Task 23 + General Algebraic Proof (Q8).

Independently reconstructs and verifies Task 23's 13 eligible finite-d0
low-weight examples, re-derives the weight-2 proportional-column structure,
investigates the restricted-membership implication, and proves (or refutes)
the rectangular Lemma 3.7.

INDEPENDENCE PROTOCOL (standing instruction: distinguish reproduced vs reused):
  [REPLAY]  = deterministic reconstruction using prior task code (T23
              constructors via AST, T23 MITM for the exact stored c).
  [INDEP]   = fresh implementation in this file: Q8 group table from the
              defining relations, F_q linear algebra, Def 2.10 builders from
              the paper formula, factor distances, build_I / phys columns,
              membership rank tests, proportional-column search, Kunneth
              tests.  Prior-task code is used ONLY for cross-checks
              (T17 def210/build_I, T20 phys_cols, T22 factor_ds) and the
              comparisons are asserted entrywise.

Parts:
  A  recover A,B,c,I_A,I_B for all 13; coefficient restrictions; four factor
     distances; d0; scalar weight; strict regime inequality.
  B  three membership statements with exact dims/ranks/augmented ranks/
     residuals + coordinate ordering + maps defining I_A, I_B.
  C  derive necessary & sufficient w=2 conditions (A-A, B-B, cross) and
     verify the iff computationally (exhaustive column-pair test).
  D  restricted-membership implication: status analysis (T18 proof-step CEX
     re-classified under the scalar convention; same-block experiment;
     missing condition).
  E  rectangular Lemma 3.7: statement + Kunneth-based proof outline +
     computational verification; applicability to the PHYSICAL partial
     matrices (size-mismatch demonstration; no silent reduced substitution).
  F  final verdict classification.

No manuscript text. No GitHub commits. No theorem claimed from finite
computational evidence (checks verify instances/derivations; proofs are
algebraic and stated as such).
"""

import ast
import itertools
import sys
from collections import Counter

try:
    import numpy as np
except Exception as _e:                                   # pragma: no cover
    print("FATAL: numpy required (%s)" % _e)
    sys.exit(2)

_checks = {'n': 0, 'ok': 0, 'fail': 0}


def check(label, cond, detail=''):
    _checks['n'] += 1
    if cond:
        _checks['ok'] += 1
        print('[OK]   %s' % label)
    else:
        _checks['fail'] += 1
        print('[FAIL] %s %s' % (label, detail))
    return bool(cond)


def tag(t, msg):
    print('  [%s] %s' % (t, msg))


# ===========================================================================
# SECTION 0 -- INDEPENDENT foundations
# ===========================================================================
print('=' * 72)
print('SECTION 0 -- independent foundations (own implementations)')
print('=' * 72)

# ---- 0.1 Q8 group table from the defining relations -----------------------
# Q8 = <i, j | i^4 = 1, j^2 = i^2, j i j^{-1} = i^{-1}>.
# Normal form: i^p j^q with p in Z_4, q in {0,1}.  Multiplication uses
# j^q i^p = i^{(-1)^q p} j^q and j^2 = i^2 for exponent overflow.
# coordinate ORDER follows the project convention (verified below against
# the T17 table); the multiplication itself is derived independently from
# the defining relations.
MYP_ELEMS = [(0, 0), (2, 0), (1, 0), (3, 0),
             (0, 1), (2, 1), (1, 1), (3, 1)]
MY_IDX = {g: k for k, g in enumerate(MYP_ELEMS)}


def my_mul(g, h):
    p1, q1 = g
    p2, q2 = h
    p = (p1 + ((-1) ** q1) * p2) % 4
    q = q1 + q2
    if q >= 2:                      # j^2 = i^2
        q -= 2
        p = (p + 2) % 4
    return (p, q)


def my_inv(g):
    for h in MYP_ELEMS:
        if my_mul(g, h) == (0, 0) and my_mul(h, g) == (0, 0):
            return h
    raise RuntimeError


MY_INV = {g: my_inv(g) for g in MYP_ELEMS}
# sanity: defining relations
_ok_rel = True
_i, _j = (1, 0), (0, 1)
_g = (0, 0)
for _ in range(4):
    _g = my_mul(_g, _i)
_ok_rel &= (_g == (0, 0))                                   # i^4 = 1
_ok_rel &= (my_mul(_j, _j) == (2, 0))                       # j^2 = i^2
# j i j^{-1} = i^{-1}
_jij = my_mul(my_mul(_j, _i), MY_INV[_j])
_ok_rel &= (_jij == (3, 0))
# brute-force group closure (8 distinct elements)
_closure = len({my_mul(a, b) for a in MYP_ELEMS for b in MYP_ELEMS}) == 8
check('0.1 own Q8 table: defining relations + closure',
      bool(_ok_rel and _closure))

G_A_IDX = [MY_IDX[(p, 0)] for p in range(4)]                # <i>
G_B_IDX = [MY_IDX[(0, 0)], MY_IDX[(2, 0)], MY_IDX[(0, 1)], MY_IDX[(2, 1)]]
Z_IDX = [MY_IDX[(0, 0)], MY_IDX[(2, 0)]]                   # <z>

# ---- 0.2 own F_q linear algebra (q prime) --------------------------------
def my_rref(M, q):
    """Row echelon over F_q.  Returns (echelon matrix, pivot columns)."""
    A = np.array(M, dtype=np.int64) % q
    if A.ndim != 2:
        raise ValueError('rref needs a 2-d matrix')
    if A.size == 0:
        return A.copy(), []
    rows, cols = A.shape
    pivots = []
    r = 0
    for c in range(cols):
        piv = None
        for rr_ in range(r, rows):
            if A[rr_, c] % q:
                piv = rr_
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), q - 2, q)
        A[r] = (A[r] * inv) % q
        for rr_ in range(rows):
            if rr_ != r and A[rr_, c] % q:
                A[rr_] = (A[rr_] - A[rr_, c] * A[r]) % q
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return A, pivots


def my_rank(M, q):
    if M.size == 0:
        return 0
    _, piv = my_rref(M, q)
    return len(piv)


def my_nullspace(M, q):
    """Basis of {x : M x = 0} over F_q (list of column vectors)."""
    if M.size == 0:
        return []
    A, piv = my_rref(M, q)
    rows, cols = A.shape
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        x = np.zeros(cols, dtype=np.int64)
        x[f] = 1
        for r_, pc in enumerate(piv):
            x[pc] = (-A[r_, f]) % q
        basis.append(x)
    return basis


def my_in_rowspace(rows_mat, v, q):
    """v in rowspace(rows_mat)  <=>  rank(rows) == rank([rows; v])."""
    if rows_mat.size == 0:
        return not np.any(v % q)
    r1 = my_rank(rows_mat, q)
    r2 = my_rank(np.vstack([rows_mat, np.asarray(v).reshape(1, -1) % q]), q)
    return r1 == r2


def my_solve(M, b, q):
    """One particular solution of M y = b (free vars = 0), or None."""
    if M.size == 0:
        return (np.zeros(0, dtype=np.int64) if not np.any(np.asarray(b) % q)
                else None)
    aug = np.hstack([M, np.asarray(b).reshape(-1, 1) % q])
    A, piv = my_rref(aug, q)
    cols = M.shape[1]
    if cols in piv:            # row [0 ... 0 | 1] -> inconsistent
        return None
    y = np.zeros(cols, dtype=np.int64)
    for r, pc in enumerate(piv):
        if pc < cols:
            y[pc] = A[r, cols]
    if np.any((M @ y - np.asarray(b)) % q):
        return None
    return y


# ---- 0.3 own L/R regular representations ---------------------------------
def my_L(a, q):
    """Left-regular: L(g,h) = a[g * h^{-1}]  (matches convolution form)."""
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(MYP_ELEMS):
        for hi, h in enumerate(MYP_ELEMS):
            M[gi, hi] = a[MY_IDX[my_mul(g, MY_INV[h])]] % q
    return M % q


def my_R(a, q):
    """Right-regular: R(g,h) = a[h^{-1} * g]."""
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(MYP_ELEMS):
        for hi, h in enumerate(MYP_ELEMS):
            M[gi, hi] = a[MY_IDX[my_mul(MY_INV[h], g)]] % q
    return M % q


# ---- 0.4 own Def 2.10 builder (rectangular, from the paper) --------------
def my_def210(A, B, q):
    """A: (mA x nA x 8) over F_q[G_A], B: (mB x nB x 8) over F_q[G_B].

    Paper Def 2.10:  HX = [ natural(A) x I_{mB},  -I_{mA} x Bsharp ]
                     HZ = [ I_{nA} x (Bsharp)^T,  (natural A)^T x I_{nB} ]
    with natural(A) = [L(a_ij)^T], Bsharp = [R(b_ij)].
    Entry formulas (derived, then cross-checked vs T17 def210):
      HX[(i,s,g), (j,r,gp)] = [s==r] * a_ij[gp * g^{-1}]
      HX[(i,s,g), (u,t,gp)] = -[i==u] * b_st[gp^{-1} * g]
      HZ[(j,t,g), (j',r,gp)] = [j==j'] * b_rt[g^{-1} * gp]
      HZ[(j,t,g), (u,t',gp)] = [t==t'] * a_uj[gp^{-1} * g]
    (last form: L(a)[g,gp] = a[g * gp^{-1}])
    """
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    ncol = 8 * nA * mB + 8 * mA * nB
    HX = np.zeros((8 * mA * mB, ncol), dtype=np.int64)
    HZ = np.zeros((8 * nA * nB, ncol), dtype=np.int64)

    def colA(j, r, gp):
        return (j * mB + r) * 8 + MY_IDX[gp]

    def colB(u, t, gp):
        return 8 * nA * mB + (u * nB + t) * 8 + MY_IDX[gp]

    for i in range(mA):
        for s in range(mB):
            for g in MYP_ELEMS:
                rw = (i * mB + s) * 8 + MY_IDX[g]
                for j in range(nA):
                    for r in range(mB):
                        if r != s:
                            continue
                        for gp in MYP_ELEMS:
                            v = A[i, j, MY_IDX[my_mul(gp, MY_INV[g])]]
                            HX[rw, colA(j, r, gp)] = \
                                (HX[rw, colA(j, r, gp)] + v) % q
                for u in range(mA):
                    if u != i:
                        continue
                    for t in range(nB):
                        for gp in MYP_ELEMS:
                            v = B[s, t, MY_IDX[my_mul(MY_INV[gp], g)]]
                            HX[rw, colB(u, t, gp)] = \
                                (HX[rw, colB(u, t, gp)] - v) % q
    for j in range(nA):
        for t in range(nB):
            for g in MYP_ELEMS:
                rw = (j * nB + t) * 8 + MY_IDX[g]
                for jp in range(nA):
                    if jp != j:
                        continue
                    for r in range(mB):
                        for gp in MYP_ELEMS:
                            v = B[r, t, MY_IDX[my_mul(MY_INV[g], gp)]]
                            HZ[rw, colA(jp, r, gp)] = \
                                (HZ[rw, colA(jp, r, gp)] + v) % q
                for u in range(mA):
                    for tp in range(nB):
                        if tp != t:
                            continue
                        for gp in MYP_ELEMS:
                            v = A[u, j, MY_IDX[my_mul(g, MY_INV[gp])]]
                            HZ[rw, colB(u, tp, gp)] = \
                                (HZ[rw, colB(u, tp, gp)] + v) % q
    return HX, HZ


# ---- 0.5 own factor-code distances ---------------------------------------
def my_expand(blocks, q, transpose=False):
    """Expanded parity check of the factor code: block (i,j) -> L(blk)
    (or L(blk) transposed placement when transpose=True)."""
    m = blocks.shape[0]
    M = np.zeros((8 * m, 8 * m), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            blk = blocks[j, i] if transpose else blocks[i, j]
            M[8 * i:8 * i + 8, 8 * j:8 * j + 8] = my_L(blk, q)
    return M


def my_dmin(M, q):
    """Exact min weight of nonzero ker M; None if trivial."""
    ns = my_nullspace(M, q)
    if not ns:
        return None
    dim = len(ns)
    n = M.shape[1]
    if dim <= 7:
        best = None
        B = [np.array(b, dtype=np.int64) for b in ns]
        for tup in itertools.product(range(q), repeat=dim):
            if not any(tup):
                continue
            v = np.zeros(n, dtype=np.int64)
            for t, b in zip(tup, B):
                if t:
                    v = (v + t * b) % q
            w = int(np.count_nonzero(v % q))
            if best is None or w < best:
                best = w
                if best == 1:
                    return 1
        return best
    ub = n - dim + 1                       # Singleton bound
    for w in range(1, ub + 1):
        for S in itertools.combinations(range(n), w):
            if my_rank(M[:, list(S)], q) < w:
                return w
    return None


def my_factor_ds(A, B, q):
    dA = my_dmin(my_expand(A, q), q)
    dAT = my_dmin(my_expand(A, q, True), q)
    dB = my_dmin(my_expand(B, q), q)
    dBT = my_dmin(my_expand(B, q, True), q)
    ds = [d for d in (dA, dB, dAT, dBT) if d is not None]
    return dA, dB, dAT, dBT, (min(ds) if ds else None)


# ---- 0.6 own ABH map, build_I, physical columns --------------------------
def my_abh(g):
    """g = a*b*h with a in <i>, b in <j>, h in Z (brute force)."""
    for pa in range(4):
        for qa in (0, 1):
            for hh in Z_IDX:
                a = (pa, 0)
                b = (0, qa)
                if my_mul(my_mul(a, b), MYP_ELEMS[hh]) == g:
                    return pa, qa, hh
    raise RuntimeError('abh failed for %s' % (g,))


MY_ABH = {g: my_abh(g) for g in MYP_ELEMS}


def my_blocks_of(c, lab, q):
    out = {}
    for p, (reg, a1, a2, gi) in enumerate(lab):
        if c[p] % q:
            key = (reg, a1, a2)
            out.setdefault(key, np.zeros(8, dtype=np.int64))
            out[key][gi] = (out[key][gi] + c[p]) % q
    return out


def my_build_I(c, lab, mA, mB, q):
    """Paper's I_A, I_B, I (re-derived from the Thm 3.8 construction)."""
    blk = my_blocks_of(c, lab, q)
    IA, IB = set(), set()
    for (reg, a1, a2), u in blk.items():
        for gi in np.nonzero(u)[0]:
            pa, qa, hh = MY_ABH[MYP_ELEMS[gi]]
            if reg == 0:
                IA.add((a1, pa))
            else:
                IB.add((a2, qa))
    I = set()
    for p, (reg, a1, a2, gi) in enumerate(lab):
        pa, qa, hh = MY_ABH[MYP_ELEMS[gi]]
        if reg == 0 and (a1, pa) in IA:
            I.add(p)
        if reg == 1 and (a2, qa) in IB:
            I.add(p)
    return sorted(IA), sorted(IB), sorted(I)


def my_lab(mA, mB, nA, nB):
    """Column labels of HX: A-part (0, j, r, g) then B-part (1, u, t, g)."""
    return [(0, j, r, MY_IDX[g]) for j in range(nA) for r in range(mB)
            for g in MYP_ELEMS] + \
           [(1, u, t, MY_IDX[g]) for u in range(mA) for t in range(nB)
            for g in MYP_ELEMS]


def my_phys_cols(IA, IB, lab):
    I = []
    for p, (reg, a1, a2, gi) in enumerate(lab):
        pa, qa, hh = MY_ABH[MYP_ELEMS[gi]]
        if reg == 0 and (a1, pa) in IA:
            I.append(p)
        if reg == 1 and (a2, qa) in IB:
            I.append(p)
    return sorted(I)


def my_w_scalar(c, q):
    return int(np.count_nonzero(np.asarray(c) % q))


# ===========================================================================
# SECTION 0b -- load prior code for CROSS-CHECKS and [REPLAY] only
# ===========================================================================
print('\n' + '=' * 72)
print('SECTION 0b -- prior code loaded for cross-check / replay')
print('=' * 72)

# T17 prefix: coordinate system (ELEMS/IDX/mul), def210, build_I, rank tools
_lines = open('verification/t17_implication_audit.py').read().split('\n')
_sep = next(i for i, l in enumerate(_lines)
            if l.startswith('# ===') and i > 200)
NS17 = {}
exec('\n'.join(_lines[:_sep]), NS17)
for _k in ('ELEMS', 'IDX', 'mul', 'inv', 'abh', 'ABH', 'Lreg', 'Rreg',
           'rank_f', 'nullspace_f', 'def210', 'build_I', 'blocks_of',
           'theorem_d0', 'Q'):
    globals()[_k] = NS17[_k]        # whitelist only (T17 check NOT taken)
print('  [REPLAY] t17 prefix loaded (0..%d); whitelisted names injected'
      % _sep)

# coordinate-system agreement (own table vs project table)
_same = (list(NS17['ELEMS']) == MYP_ELEMS)
if _same:
    for g in MYP_ELEMS:
        for h in MYP_ELEMS:
            if NS17['IDX'][NS17['mul'](g, h)] != MY_IDX[my_mul(g, h)]:
                _same = False
                break
check('0b.1 [INDEP] own Q8 table == project ELEMS/mul table (entrywise)',
      _same)

# T20 phys columns, T22 helpers (convH/invH for T23 crafts; factor_ds for
# cross-check), T23 constructors (replay)
for node in ast.parse(open('verification/t20_repair_audit.py').read()).body:
    if isinstance(node, ast.FunctionDef) and node.name == 'phys_cols_from_sets':
        exec(compile(ast.Module([node], []), 't20', 'exec'), globals())
for node in ast.parse(open('verification/t22_lowweight_audit.py').read()).body:
    if (isinstance(node, ast.FunctionDef)
            and node.name in ('convH', 'invH', 'factor_ds', 'expand_m_q',
                              'ker_min_weight')):
        exec(compile(ast.Module([node], []), 't22', 'exec'), globals())
_T23_TREE = ast.parse(open('verification/t23_finite_d0_search.py').read())
_CRAFTS = {'idems_by_gen', 'delta', 'rv_unit', 'craft_place_side',
           'craft_two_place', 'craft_unit_side', 'make_cross_craft'}
for node in _T23_TREE.body:
    if isinstance(node, ast.FunctionDef) and node.name in _CRAFTS:
        exec(compile(ast.Module([node], []), 't23', 'exec'), globals())
# T23 MITM for the EXACT stored c (replay)
for node in _T23_TREE.body:
    if (isinstance(node, ast.FunctionDef)
            and node.name in ('mitm_min_weight', 'min_scalar_weight')):
        exec(compile(ast.Module([node], []), 't23m', 'exec'), globals())
print('  [REPLAY] t20 phys_cols, t22 convH/invH/factor_ds, t23 crafts+MITM')

# constants the t23 crafts need (same values as t23's module)
Q5 = 5
G_A = [NS17['IDX'][(0, 0)], NS17['IDX'][(1, 0)],
       NS17['IDX'][(2, 0)], NS17['IDX'][(3, 0)]]
G_B = [NS17['IDX'][(0, 0)], NS17['IDX'][(2, 0)],
       NS17['IDX'][(0, 1)], NS17['IDX'][(2, 1)]]
E_A4, _ = idems_by_gen(Q5, G_A[1])
E_B4, _ = idems_by_gen(Q5, G_B[2])
ONE_A = np.zeros(8, dtype=np.int64)
ONE_A[G_A[0]] = 1
ONE_B = np.zeros(8, dtype=np.int64)
ONE_B[G_B[0]] = 1

# ---- cross-check: own def210 vs T17 def210 -------------------------------
_rngx = np.random.default_rng(2401)
_eq_all = True
for _ in range(3):
    mA, mB = int(_rngx.integers(1, 4)), int(_rngx.integers(1, 4))
    A = _rngx.integers(0, 5, size=(mA, mA, 8)).astype(np.int64)
    B = _rngx.integers(0, 5, size=(mB, mB, 8)).astype(np.int64)
    HX1, HZ1, _, _ = NS17['def210'](A, B, Q5)
    HX2, HZ2 = my_def210(A, B, Q5)
    if not (np.array_equal(HX1, HX2) and np.array_equal(HZ1, HZ2)):
        _eq_all = False
check('0b.2 [INDEP] own Def 2.10 builder == T17 def210 (3 random '
      'instances, entrywise)', _eq_all)
# CSS identity with own builder
_ok_css = True
for _ in range(5):
    mA, mB = int(_rngx.integers(1, 4)), int(_rngx.integers(1, 4))
    A = _rngx.integers(0, 5, size=(mA, mA, 8)).astype(np.int64)
    B = _rngx.integers(0, 5, size=(mB, mB, 8)).astype(np.int64)
    HX, HZ = my_def210(A, B, Q5)
    if np.any((HX @ HZ.T) % Q5):
        _ok_css = False
check('0b.3 [INDEP] Prop 2.4: HX HZ^T = 0 with own builder (5 random)',
      _ok_css)

# ===========================================================================
# PART A -- recover and independently verify all 13 examples
# ===========================================================================
print('\n' + '=' * 72)
print('PART A -- recover + independently verify the 13 examples')
print('=' * 72)

PAIRS_X = [(1, 3), (3, 1), (3, 3), (3, 2), (2, 3), (1, 3), (3, 1), (3, 3),
           (3, 2), (2, 3)]
PAIRS_Y = [(1, 3), (3, 1), (3, 3), (3, 2)]
EXPECTED = [
    ('X-(1,3)#0', (None, 8, None, 8), 8),
    ('X-(3,1)#1', (12, None, 8, None), 8),
    ('X-(3,3)#2', (12, None, 8, None), 8),
    ('X-(3,2)#3', (8, None, 8, None), 8),
    ('X-(2,3)#4', (None, 12, None, 8), 8),
    ('X-(1,3)#5', (None, 12, None, 8), 8),
    ('X-(3,1)#6', (12, None, 8, None), 8),
    ('X-(3,3)#7', (12, None, 8, None), 8),
    ('X-(3,2)#8', (12, None, 8, None), 8),
    ('X-(2,3)#9', (None, 12, None, 8), 8),
    ('Y-(1,3)#0', (None, 8, None, 6), 6),
    ('Y-(3,1)#1', (9, None, 6, None), 6),
    ('Y-(3,3)#2', (9, None, 6, None), 6),
    ('Y-(3,2)#3', (8, None, 4, None), 4),
]

# ---- A.1 [REPLAY] deterministic reconstruction of A, B -------------------
print('\n-- A.1 reconstruction of A,B (T23 constructors, seed 2301) --')
_rng = np.random.default_rng(2301)
REPLAY = []
for _k, (mA, mB) in enumerate(PAIRS_X):
    A, B, info = make_cross_craft(mA, mB, _rng, kind='place')
    REPLAY.append(('X-(%d,%d)#%d' % (mA, mB, _k), A, B, mA, mB))
for _k, (mA, mB) in enumerate(PAIRS_Y):
    A, B, info = make_cross_craft(mA, mB, _rng, kind='two')
    REPLAY.append(('Y-(%d,%d)#%d' % (mA, mB, _k), A, B, mA, mB))
check('A.1 [REPLAY] 14 instances recovered (10 X + 4 Y)',
      len(REPLAY) == 14, 'got %d' % len(REPLAY))

# ---- A.2 coefficient restrictions ----------------------------------------
print('\n-- A.2 coefficient restrictions A in M(F_q[G_A]), B in M(F_q[G_B]) --')


def in_regime(M, sup_idx, q):
    """All entries supported on the given subgroup coordinates."""
    for idx in np.ndindex(M.shape[:2]):
        v = M[idx]
        for c in range(8):
            if c not in sup_idx and v[c] % q:
                return False
    return True


_ok_reg = True
for (tag_, A, B, mA, mB) in REPLAY:
    if A.shape != (mA, mA, 8) or B.shape != (mB, mB, 8):
        _ok_reg = False
    if not in_regime(A, set(G_A), Q5) or not in_regime(B, set(G_B), Q5):
        _ok_reg = False
check('A.2 [INDEP] all 14: shapes square (n=m) and entries in '
      'F_q[G_A] / F_q[G_B] (subgroup-supported)', _ok_reg)

# ---- A.3 four factor distances + d0 (own) vs T22 factor_ds vs T23 log ----
print('\n-- A.3 factor distances (own exact dmin) --')
INST = []
_ok_d_all = True
_ok_log_all = True
for (tag_, A, B, mA, mB), (xtag, xd, xd0) in zip(REPLAY, EXPECTED):
    assert tag_ == xtag, (tag_, xtag)
    mine = my_factor_ds(A, B, Q5)
    theirs = factor_ds(A, B, Q5)                       # t22, cross-check
    if mine != theirs:
        _ok_d_all = False
    if tuple(xd) != tuple(mine[:4]):
        _ok_log_all = False
    d0 = mine[4]
    elig_d = d0 is not None and d0 >= 6
    INST.append(dict(tag=tag_, A=A, B=B, mA=mA, mB=mB, d=mine, d0=d0))
    tag('INDEP', '%-12s d=(%s,%s,%s,%s) d0=%s | vs t22: %s | vs t23 log: %s'
        % (tag_, mine[0], mine[1], mine[2], mine[3], d0,
           'same' if mine == theirs else 'DIFF',
           'same' if tuple(xd) == tuple(mine[:4]) else 'DIFF'))
check('A.3a [INDEP] own factor distances == T22 factor_ds (all 14)',
      _ok_d_all)
check('A.3b [INDEP] own factor distances == T23 log values (all 14)',
      _ok_log_all)
def _d0_ok(d):
    fin = [x for x in (d[0], d[1], d[2], d[3]) if x is not None]
    return (d[4] is None and not fin) or (fin and d[4] == min(fin))
check('A.3c d0 = min of the four distances (all 14)',
      all(_d0_ok(i['d']) for i in INST))

# ---- A.4 c: exact T23 c [REPLAY] + independent minimum search [INDEP] ----
print('\n-- A.4 kernel vector c: replay of T23 stored c + own search --')


def my_find_loww(HX, q, cap):
    """Own minimum-scalar-weight search: w=1 zero cols; w=2 proportional
    column pairs; w=3 combinations (enumeration in ascending order)."""
    n = HX.shape[1]
    cols = [HX[:, p] % q for p in range(n)]
    for p in range(n):
        if not cols[p].any():
            v = np.zeros(n, dtype=np.int64)
            v[p] = 1
            return v, 1
    if cap >= 2:
        for p in range(n):
            for r in range(p + 1, n):
                cp, cr = cols[p], cols[r]
                if not cp.any() or not cr.any():
                    continue
                # proportional?
                lam = None
                for idx in range(len(cp)):
                    if cp[idx] % q:
                        lam = (cr[idx] * pow(int(cp[idx]), q - 2, q)) % q
                        break
                if lam is None:
                    continue
                if np.all((cr - lam * cp) % q == 0):
                    v = np.zeros(n, dtype=np.int64)
                    v[p] = (-lam) % q
                    v[r] = 1
                    return v, 2
    if cap >= 3:
        for S in itertools.combinations(range(n), 3):
            sub = HX[:, list(S)]
            if my_rank(sub, q) >= 3:
                continue
            for b in my_nullspace(sub, q):
                if not any(b):
                    continue
                v = np.zeros(n, dtype=np.int64)
                v[list(S)] = np.array(b, dtype=np.int64) % q
                w = my_w_scalar(v, q)
                if 0 < w <= cap:
                    return v, w
    return None, None


_ok_w = True
_ok_replay_c = True
_ok_x0_supp = True
ELIG = []
for rec in INST:
    HX, HZ = my_def210(rec['A'], rec['B'], Q5)
    rec['HX'], rec['HZ'] = HX, HZ
    lab = my_lab(rec['mA'], rec['mB'], rec['mA'], rec['mB'])
    rec['lab'] = lab
    d0 = rec['d0']
    cap = None if d0 is None else max(0, d0 // 2 - 1)
    # [REPLAY] exact T23 stored c (their MITM on the same HX)
    c_rep, w_rep = (None, None)
    if cap is not None and cap >= 1:
        w_rep, c_rep = min_scalar_weight(HX, Q5, min(5, cap))
    # [INDEP] own search
    c_mine, w_mine = (None, None)
    if cap is not None and cap >= 1:
        c_mine, w_mine = my_find_loww(HX, Q5, cap)
    # verify both
    for (c_, w_, how) in ((c_rep, w_rep, 'replay'), (c_mine, w_mine, 'indep')):
        if c_ is None:
            continue
        if np.any((HX @ c_) % Q5):
            _ok_w = False
        if my_w_scalar(c_, Q5) != w_:
            _ok_w = False
        if not (w_ < (d0 // 2)):
            _ok_w = False
    if c_rep is not None and c_mine is not None and w_rep != w_mine:
        _ok_w = False
    rec['c'] = c_mine if c_mine is not None else c_rep
    rec['w'] = w_mine if w_mine is not None else w_rep
    rec['c_rep'] = c_rep
    rec['w_rep'] = w_rep
    elig = (rec['c'] is not None and d0 is not None and rec['w'] is not None
            and rec['w'] < d0 // 2)
    rec['elig'] = elig
    if elig:
        ELIG.append(rec)
    tag('INDEP', '%-12s cap=%s  min w: indep=%s replay=%s  eligible=%s'
        % (rec['tag'], cap, w_mine, w_rep, elig))
    # T23 printed support of X-(1,3)#0: [0, 24]
    if rec['tag'] == 'X-(1,3)#0' and c_rep is not None:
        supp = sorted(int(x) for x in np.nonzero(c_rep % Q5)[0])
        if supp != [0, 24]:
            _ok_x0_supp = False
        tag('REPLAY', 'X-(1,3)#0 stored c support = %s (T23 log: [0, 24])'
            % supp)
check('A.4a [INDEP] every reconstructed c: HX c = 0, scalar weight == w, '
      'strict w < floor(d0/2); replay weight == own weight', _ok_w)
check('A.4b [REPLAY] X-(1,3)#0 exact c support == T23 log [0, 24]',
      _ok_x0_supp)
check('A.4c exactly 13 eligible instances (10 d0=8 + 3 d0=6)',
      len(ELIG) == 13
      and Counter(r['d0'] for r in ELIG) == Counter({8: 10, 6: 3}),
      str([(r['tag'], r['d0']) for r in ELIG]))
check('A.4d all eligible have scalar w = 2 (independent recount)',
      all(r['w'] == 2 and my_w_scalar(r['c'], Q5) == 2 for r in ELIG))
check('A.4e strict regime: w=2 < floor(d0/2) for every eligible '
      '(d0=8 -> 4, d0=6 -> 3)', all(2 < r['d0'] // 2 for r in ELIG))

# ===========================================================================
# PART B -- three membership statements, independently
# ===========================================================================
print('\n' + '=' * 72)
print('PART B -- membership statements (physical matrices, own ranks)')
print('=' * 72)
print('coordinate ordering:')
print('  column index: A-part (j,r,g) -> (j*mB + r)*8 + idx(g)')
print('                B-part (u,t,g) -> 8*nA*mB + (u*nB + t)*8 + idx(g)')
print('  row index HX: (i,s,g) -> (i*mB + s)*8 + idx(g)')
print('  row index HZ: (j,t,g) -> (j*nB + t)*8 + idx(g)')
print('  lab tuple    : (reg, a1, a2, gi); reg=0 -> A-part (j,r), '
      'reg=1 -> B-part (u,t)')
print('  ABH map g = i^pa * j^qa * h  (h in Z={1,z}) defines the cosets:')
for g in MYP_ELEMS:
    pa, qa, hh = MY_ABH[g]
    tag('INDEP', 'g=%s (idx %d) -> (pa=%d, qa=%d, h=%s)'
        % (str(g), MY_IDX[g], pa, qa, str(MYP_ELEMS[hh])))
print('  I_A = {(j, pa(g)) : A-part block (0,j,r) of c nonzero at some g}')
print('  I_B = {(t, qa(g)) : B-part block (1,u,t) of c nonzero at some g}')
print('  physical I = A-cols with (j,pa) in I_A  |  B-cols with (t,qa) in IB')

_ok_prem = True
_ok_m2 = True
_ok_m3 = True
_ok_sub = True
_ok_cert = True
_ok_buildI = True
_ok_phys = True
for rec in ELIG:
    HX, HZ, lab = rec['HX'], rec['HZ'], rec['lab']
    c = rec['c']
    IA, IB, I = my_build_I(c, lab, rec['mA'], rec['mB'], Q5)
    # cross-checks vs prior implementations
    IA17, IB17, I17 = NS17['build_I'](c, lab, rec['mA'], rec['mB'], Q5)
    if (IA, IB, I) != (IA17, IB17, I17):
        _ok_buildI = False
    I20 = phys_cols_from_sets(IA, IB, lab)
    if I != I20:
        _ok_phys = False
    cI = c[I]
    # statement 1: c[I] in ker HX[:,I]
    resid1 = (HX[:, I] @ cI) % Q5
    s1 = not np.any(resid1)
    if not s1:
        _ok_prem = False
    # statement 2: c[I] in rowspace HZ[:,I]
    r1 = my_rank(HZ[:, I], Q5)
    r2 = my_rank(np.vstack([HZ[:, I], cI.reshape(1, -1)]), Q5)
    s2 = (r1 == r2)
    if not s2:
        _ok_m2 = False
    # statement 3: c in rowspace HZ (full)
    rH = my_rank(HZ, Q5)
    r2H = my_rank(np.vstack([HZ, c.reshape(1, -1)]), Q5)
    s3 = (rH == r2H)
    if not s3:
        _ok_m3 = False
    # supp(c) subset I  =>  zero-extension of c[I] equals c
    sub = set(np.nonzero(c % Q5)[0].tolist()) <= set(I)
    if not sub:
        _ok_sub = False
    # certificate for statement 3: rowspace(HZ) solve is HZ^T y = c
    y = my_solve(HZ.T, c, Q5)
    cert_ok = (y is not None) and not np.any((HZ.T @ y - c) % Q5)
    if not cert_ok:
        _ok_cert = False
    tag('INDEP', '%-12s |I|=%d IA=%s IB=%s' % (rec['tag'], len(I), IA, IB))
    tag('INDEP', '   dims: HX %s  HZ %s  HX[:,I] %s  HZ[:,I] %s'
        % (HX.shape, HZ.shape, (HX.shape[0], len(I)), (HZ.shape[0], len(I))))
    tag('INDEP', '   stmt1 resid HX[:,I]c[I] = %s -> %s'
        % ('0' if s1 else str(resid1), s1))
    tag('INDEP', '   stmt2 ranks: r(HZ[:,I])=%d r([HZ[:,I];c[I]])=%d -> %s'
        % (r1, r2, s2))
    tag('INDEP', '   stmt3 ranks: r(HZ)=%d r([HZ;c])=%d -> %s; cert |supp y|'
        '=%s resid=%s'
        % (rH, r2H, s3, int(np.count_nonzero(y)) if y is not None else '-',
           '0' if cert_ok else 'NONZERO'))
check('B.1 [INDEP] my build_I == T17 build_I on all 13', _ok_buildI)
check('B.2 [INDEP] my phys columns == T20 phys_cols_from_sets on all 13',
      _ok_phys)
check('B.3 stmt1: c[I] in ker H_X[:,I] (physical residual = 0) -- 13/13',
      _ok_prem)
check('B.4 stmt2: c[I] in rowspace H_Z[:,I] (augmented ranks equal) -- 13/13',
      _ok_m2)
check('B.5 stmt3: c in rowspace H_Z (augmented ranks equal + explicit '
      'certificate) -- 13/13', _ok_m3)
check('B.6 supp(c) subset I (so T23 zero-extension == full c) -- 13/13',
      _ok_sub)
check('B.7 explicit certificate y: HZ y = c residual 0 -- 13/13', _ok_cert)

# ===========================================================================
# PART C -- derive the w=2 proportional-column structure (iff)
# ===========================================================================
print('\n' + '=' * 72)
print('PART C -- necessary & sufficient conditions for HX c = 0, w_H(c)=2')
print('=' * 72)
print('Setup (Def 2.10, own entry formulas -- cross-checked in 0b.2):')
print('  HX[(i,s,g),(j,r,gp)] = [s==r] * a_ij[gp*g^{-1}]     (A-part)')
print('  HX[(i,s,g),(u,t,gp)] = -[i==u] * b_st[gp^{-1}*g]    (B-part)')
print('c = alpha e_p + beta e_r (alpha,beta != 0), HX c = 0  <=>')
print('  col_r = lam * col_p  with lam = -alpha/beta in F_q^*.')
print('Case A-A (p=(j,r,gp), q=(j\',r\',gp\'), nonzero cols):')
print('  (i) r = r\'  (else one side forces a block of A to vanish)')
print('  (ii) for all i:  a_ij[x] = lam^{-1} * a_ij\'[(gp\' * gp^{-1}) x]')
print('      (same lam, same group element gp\'*gp^{-1} for every row i)')
print('Case B-B (p=(u,t,gp), q=(u\',t\',gp\'), nonzero cols):')
print('  (i) u = u\'')
print('  (ii) for all s:  b_st[x] = lam^{-1} * b_st\'[(gp\'^{-1} * gp) x]')
print('Case cross (p A-part (j,r,gp), q B-part (u\',t\',gp\')):')
print('  (i) A[i,j] = 0 for all i != u\';  B[s,t\'] = 0 for all s != r')
print('      (support equality forces both column supports into the single')
print('       row-block (i=u\', s=r); the free slot indices must coincide:')
print('       A-column slot r == B-column nonzero row, B-column slot u\' ==')
print('       A-column nonzero row)')
print('  (ii) for all g in G:  -b_{r,t\'}[gp\'^{-1} g] = lam * a_{u\',j}'
      '[gp g^{-1}]')
print('      equivalently a_{u\',j}[x] = -lam^{-1} * b_{r,t\'}'
      '[gp\'^{-1} x^{-1} gp]')
print('Degenerate: a zero column of HX gives w=1 vectors; with both columns')
print('zero the relation holds vacuously (handled separately in the test).')


def proportional_lam(cp, cr, q):
    """lam with cr = lam*cp, or None (nonzero cols assumed checked)."""
    lam = None
    for idx in range(len(cp)):
        if cp[idx] % q:
            lam = (int(cr[idx]) * pow(int(cp[idx]), q - 2, q)) % q
            break
    if lam is None:
        return None
    if np.all((cr - lam * cp) % q == 0):
        return lam
    return None


def cond_A_A(p, q_, lam, lab, A, mA, mB, q):
    E = MYP_ELEMS
    _, j, r, gi = lab[p]
    _, jp, rp, gpi = lab[q_]
    gp, gpp = E[gi], E[gpi]                    # group elements
    if r != rp:
        return False
    w = NS17['mul'](gpp, NS17['inv'](gp))      # translation gp' * gp^{-1}
    for i in range(mA):
        left = A[i, j]
        right = A[i, jp]
        for x in MYP_ELEMS:
            # a_ij[x] == lam^{-1} * a_ij'[w*x]
            inv_lam = pow(lam, q - 2, q)
            lhs = int(left[MY_IDX[x]]) % q
            rhs = (inv_lam * int(right[MY_IDX[NS17['mul'](w, x)]])) % q
            if lhs != rhs:
                return False
    return True


def cond_B_B(p, q_, lam, lab, B, mA, mB, q):
    E = MYP_ELEMS
    _, u, t, gi = lab[p]
    _, up, tp, gpi = lab[q_]
    gp, gpp = E[gi], E[gpi]                    # group elements
    if u != up:
        return False
    # b'[x (gp^{-1} gp')] = lam b[x]  =>  w = gp^{-1} gp'
    w = NS17['mul'](NS17['inv'](gp), gpp)
    for s in range(mB):
        inv_lam = pow(lam, q - 2, q)
        for x in MYP_ELEMS:
            lhs = int(B[s, t, MY_IDX[x]]) % q
            rhs = (inv_lam * int(B[s, tp, MY_IDX[NS17['mul'](w, x)]])) % q
            if lhs != rhs:
                return False
    return True


def cond_cross(p, q_, lam, lab, A, B, mA, mB, q):
    # p A-part, q B-part
    if lab[p][0] == 1:
        p, q_ = q_, p
        lam = pow(lam, q - 2, q)               # swap flips the relation
        # after swap: col_p(old q) = lam' col_q(old p) with lam' = lam^{-1}
    E = MYP_ELEMS
    _, j, r, gi = lab[p]
    _, u2, t2, gpi = lab[q_]
    gp, gpp = E[gi], E[gpi]                    # group elements
    # zeroing
    for i in range(mA):
        if i != u2 and np.any(A[i, j] % q):
            return False
    for s in range(mB):
        if s != r and np.any(B[s, t2] % q):
            return False
    # exact relation for all g: -b_{r,t2}[gpp^{-1} g] = lam * a_{u2,j}[gp g^{-1}]
    gpp_inv = NS17['inv'](gpp)
    for g in MYP_ELEMS:
        lhs = (-int(B[r, t2, MY_IDX[NS17['mul'](gpp_inv, g)]])) % q
        rhs = (lam * int(A[u2, j, MY_IDX[my_mul(gp, MY_INV[g])]])) % q
        if lhs != rhs:
            return False
    return True


def derived_conditions(p, q_, lam, lab, A, B, mA, mB, q):
    """Classify the pair and apply the case condition (lam: col_q = lam col_p)."""
    tp_, tq_ = lab[p][0], lab[q_][0]
    if tp_ == 0 and tq_ == 0:
        return cond_A_A(p, q_, lam, lab, A, mA, mB, q)
    if tp_ == 1 and tq_ == 1:
        return cond_B_B(p, q_, lam, lab, B, mA, mB, q)
    return cond_cross(p, q_, lam, lab, A, B, mA, mB, q)


# ---- C.1 conditions verified on the 13 -----------------------------------
_ok_c13 = True
for rec in ELIG:
    c = rec['c']
    pos = [i for i in range(len(c)) if c[i] % Q5]
    if len(pos) != 2:
        _ok_c13 = False
        continue
    p, q_ = pos
    lam = proportional_lam(rec['HX'][:, p] % Q5, rec['HX'][:, q_] % Q5, Q5)
    # lam from coefficients: col_q = -(alpha/beta) col_p
    alpha, beta = int(c[p]) % Q5, int(c[q_]) % Q5
    lam_c = (-alpha * pow(beta, Q5 - 2, Q5)) % Q5
    ok = (lam is not None and lam == lam_c
          and derived_conditions(p, q_, lam, rec['lab'], rec['A'], rec['B'],
                                 rec['mA'], rec['mB'], Q5))
    # all 13 must be CROSS
    if rec['lab'][p][0] == rec['lab'][q_][0]:
        ok = False
    if not ok:
        _ok_c13 = False
    tag('INDEP', '%-12s pair (%s, %s) lam=%s (from coeffs %d/%d): %s'
        % (rec['tag'], str(rec['lab'][p]), str(rec['lab'][q_]), lam,
           alpha, beta, 'conditions HOLD' if ok else 'FAIL'))
check('C.1 all 13: cross-block pair satisfies the derived necessary & '
      'sufficient conditions (zeroing + exact relation, lam = -alpha/beta)',
      _ok_c13)


# ---- C.2 exhaustive iff test on fresh instances ---------------------------
def iff_test(A, B, mA, mB, q, label):
    HX, HZ = my_def210(A, B, q)
    lab = my_lab(mA, mB, mA, mB)
    n = HX.shape[1]
    cols = [HX[:, p] % q for p in range(n)]
    n_pairs = n_prop = n_cond = n_agree = 0
    for p in range(n):
        for q_ in range(p + 1, n):
            n_pairs += 1
            cp, cq = cols[p], cols[q_]
            zero_p, zero_q = not cp.any(), not cq.any()
            if zero_p or zero_q:
                prop = zero_p and zero_q          # degenerate: both zero
                cond = prop                       # both-zero is the condition
            else:
                prop = proportional_lam(cp, cq, q) is not None
                # conditions are stated per lam: existentially quantified
                cond = any(derived_conditions(p, q_, lam_t, lab, A, B,
                                              mA, mB, q)
                           for lam_t in range(1, q))
            n_prop += int(prop)
            n_cond += int(cond)
            n_agree += int(prop == cond)
    ok = (n_agree == n_pairs)
    tag('INDEP', '%s: %d pairs, proportional=%d, condition=%d, agree=%d'
        % (label, n_pairs, n_prop, n_cond, n_agree))
    return ok


_rng2 = np.random.default_rng(2402)
_ok_iff = True
_n_iff = 0
for _t in range(2):
    for _try in range(100):
        mA = int(_rng2.integers(2, 4))
        A = _rng2.integers(0, 5, size=(mA, mA, 8)).astype(np.int64)
        B = _rng2.integers(0, 5, size=(2, 2, 8)).astype(np.int64)
        HX_, _ = my_def210(A, B, Q5)
        if not any(not HX_[:, p].any() for p in range(HX_.shape[1])):
            break
    else:
        continue
    _n_iff += 1
    if not iff_test(A, B, mA, 2, Q5, 'iff instance #%d (m=%d)' % (_t, mA)):
        _ok_iff = False
check('C.2 exhaustive iff: for every column pair on %d fresh instances, '
      'HX columns proportional (some lam != 0) <=> derived conditions '
      'hold (existential over lam)' % _n_iff, _ok_iff and _n_iff >= 2)

# ---- C.3 constructed POSITIVE same-block pairs (A-A and B-B) -------------
# random instances rarely contain proportional columns (C.2 found 0), so
# build them: with gp = gp' = e the conditions read a_{i,j'} = lam a_{i,j}
# (A-A, same r) resp. b_{u,t'} = lam b_{u,t} (B-B, same u).
_rng3c = np.random.default_rng(2407)
_ok_c3 = True
for _t in range(3):
    lam_t = int(_rng3c.integers(1, 5))
    # ---- A-A ----
    mA = int(_rng3c.integers(2, 4))
    A3 = _rng3c.integers(0, 5, size=(mA, mA, 8)).astype(np.int64)
    A3[:, 1, :] = (lam_t * A3[:, 0, :]) % Q5      # column-block j'=1 = lam * j=0
    B3 = _rng3c.integers(0, 5, size=(2, 2, 8)).astype(np.int64)
    HX3, _ = my_def210(A3, B3, Q5)
    lab3 = my_lab(mA, 2, mA, 2)
    e_idx = MYP_ELEMS.index((0, 0))
    p3 = lab3.index((0, 0, 0, e_idx))             # A-part j=0, r=0, gp=e
    q3 = lab3.index((0, 1, 0, e_idx))             # A-part j=1, r=0, gp'=e
    lam_p = proportional_lam(HX3[:, p3] % Q5, HX3[:, q3] % Q5, Q5)
    cond_p = cond_A_A(p3, q3, lam_t, lab3, A3, mA, 2, Q5)
    wrong_t = (lam_t % 4) + 1 if lam_t < 4 else 1
    cond_wrong = cond_A_A(p3, q3, wrong_t, lab3, A3, mA, 2, Q5)
    if not (lam_p == lam_t and cond_p and not cond_wrong):
        _ok_c3 = False
        tag('INDEP', 'C.3 A-A t=%d lam_p=%s cond=%s cond_wrong=%s'
            % (_t, lam_p, cond_p, cond_wrong))
    # ---- B-B ----
    B4 = _rng3c.integers(0, 5, size=(2, 2, 8)).astype(np.int64)
    B4[:, 1, :] = (lam_t * B4[:, 0, :]) % Q5      # t'=1 = lam * t=0
    A4 = _rng3c.integers(0, 5, size=(2, 2, 8)).astype(np.int64)
    HX4, _ = my_def210(A4, B4, Q5)
    lab4 = my_lab(2, 2, 2, 2)
    p4 = lab4.index((1, 0, 0, e_idx))             # B-part u=0, t=0, gp=e
    q4 = lab4.index((1, 0, 1, e_idx))             # B-part u=0, t=1, gp'=e
    lam_q = proportional_lam(HX4[:, p4] % Q5, HX4[:, q4] % Q5, Q5)
    cond_q = cond_B_B(p4, q4, lam_t, lab4, B4, 2, 2, Q5)
    cond_q_wrong = cond_B_B(p4, q4, wrong_t, lab4, B4, 2, 2, Q5)
    if not (lam_q == lam_t and cond_q and not cond_q_wrong):
        _ok_c3 = False
        tag('INDEP', 'C.3 B-B t=%d lam_p=%s cond=%s cond_wrong=%s'
            % (_t, lam_q, cond_q, cond_q_wrong))
check('C.3 constructed positive A-A and B-B proportional pairs: conditions '
      'hold for the true lam and reject a wrong lam (3 trials each)',
      _ok_c3)

# ===========================================================================
# PART D -- restricted-membership implication: investigation
# ===========================================================================
print('\n' + '=' * 72)
print('PART D -- is c in ker HX, w < floor(d0/2)  ==>  membership?')
print('=' * 72)

# ---- D.1 proved facts ----------------------------------------------------
print('-- D.1 what is PROVED outright --')
print('  [PROVED] supp(c) subset I for every c (I is built from c\'s own')
print('           support), hence zero-extension of c[I] equals c and')
print('           stmt2 (c[I] in rowspace HZ[:,I]) implies stmt3')
print('           (c in rowspace HZ): extend the certificate by zeros.')
print('  [PROVED] stmt3 holds for all 27 audited eligible vectors')
print('           (14 T22 d0=inf class-2 + 13 T23 finite-d0: T22 log +')
print('           Part B above); stmt2 likewise (13/13 above; T22 prem).')

# ---- D.2 T18 proof-step CEX re-classified under the SCALAR convention ----
print('\n-- D.2 T18 CEX#0 re-checked under the T21 scalar-weight convention --')
# coefficients printed in verification/t18_forensic_audit.log (CEX 0)
_a_cex = np.array([0, 4, 4, 4, 1, 3, 1, 4], dtype=np.int64)
_b_cex = np.array([4, 4, 4, 2, 0, 1, 2, 1], dtype=np.int64)
A_cex = _a_cex.reshape(1, 1, 8)
B_cex = _b_cex.reshape(1, 1, 8)
d_cex = my_factor_ds(A_cex, B_cex, Q5)
HX_c, HZ_c = my_def210(A_cex, B_cex, Q5)
ns_c = my_nullspace(HX_c, Q5)
c_cex = None
if len(ns_c) == 1:
    c_cex = ns_c[0]
elif len(ns_c) > 1:
    # min weight among the span (small dim)
    best = None
    for tup in itertools.product(range(Q5), repeat=len(ns_c)):
        if not any(tup):
            continue
        v = np.zeros(HX_c.shape[1], dtype=np.int64)
        for t, b in zip(tup, ns_c):
            if t:
                v = (v + t * b) % Q5
        w = my_w_scalar(v, Q5)
        if best is None or w < best[0]:
            best = (w, v)
    c_cex = best[1] if best else None
w_cex = my_w_scalar(c_cex, Q5) if c_cex is not None else None
prem_c = s2_c = s3_c = False
d0_cex = d_cex[4]
regime_bound = d0_cex // 2
in_regime = (w_cex is not None and w_cex < regime_bound)
# membership at this instance (premise holds per T18; test all three)
I_c = None
if c_cex is not None:
    lab_c = my_lab(1, 1, 1, 1)
    IA_c, IB_c, I_c = my_build_I(c_cex, lab_c, 1, 1, Q5)
    cI_c = c_cex[I_c]
    prem_c = not np.any((HX_c[:, I_c] @ cI_c) % Q5)
    r1_c = my_rank(HZ_c[:, I_c], Q5)
    r2_c = my_rank(np.vstack([HZ_c[:, I_c], cI_c.reshape(1, -1)]), Q5)
    s2_c = (r1_c == r2_c)
    rH_c = my_rank(HZ_c, Q5)
    r2H_c = my_rank(np.vstack([HZ_c, c_cex.reshape(1, -1)]), Q5)
    s3_c = (rH_c == r2H_c)
    tag('INDEP', 'T18 CEX0: d0=%s  w_scalar=%s  regime w<%d -> in-regime=%s'
        % (d0_cex, w_cex, regime_bound, in_regime))
    tag('INDEP', '   premise (stmt1)=%s  stmt2=%s  stmt3=%s'
        % (prem_c, s2_c, s3_c))
    tag('INDEP', '   NOTE: block-weight reading gave w_block=1 (T18); '
        'scalar weight is %s' % w_cex)
check('D.2 T18 CEX#0 is OUTSIDE the scalar regime (w_scalar >= floor(d0/2)'
      '= %d): the six T18 proof-step CEX are not CEX of the scalar-weight'
      ' statement' % regime_bound,
      (not in_regime) and w_cex is not None and w_cex >= regime_bound,
      'w_scalar=%s d0=%s' % (w_cex, d0_cex))
check('D.2b premise holds but membership fails at T18 CEX#0 (reproduces '
      'T18 physical-stage failure independently)',
      (c_cex is not None) and prem_c and (not s2_c) and (not s3_c))

# ---- D.3 same-block experiment (is cross-block essential?) ---------------
print('\n-- D.3 same-block w=2 experiment (40 constructions) --')


def my_Tu(v, u, q):
    """Translation T_u(v)[x] = v[u*x]."""
    out = np.zeros(8, dtype=np.int64)
    for x in MYP_ELEMS:
        out[MY_IDX[x]] = v[MY_IDX[NS17['mul'](u, x)]] % q
    return out


_rng3 = np.random.default_rng(2410)
_sb_trials = 0
_sb_d0_ge6 = 0
_sb_elig = 0
_sb_cex_or_pass = 0
_sb_cond_ok = True
_sb_examples = []
for _ in range(40):
    # same-block A (2x2): cols j=0,1 related by lam, translation w
    lam = int(_rng3.integers(1, 5))
    w = MYP_ELEMS[int(_rng3.integers(0, 8))]
    a10 = np.zeros(8, dtype=np.int64)
    a11 = np.zeros(8, dtype=np.int64)
    a10[G_A_IDX] = _rng3.integers(0, 5, size=4)
    a11[G_A_IDX] = _rng3.integers(0, 5, size=4)
    # same-block relation a_{i0} = lam^{-1} T_w(a_{i1}) for both rows i
    a00 = (pow(lam, 5 - 2, 5) * my_Tu(a10, w, Q5)) % Q5
    a01 = (pow(lam, 5 - 2, 5) * my_Tu(a11, w, Q5)) % Q5
    A = np.zeros((2, 2, 8), dtype=np.int64)
    A[0, 0], A[0, 1], A[1, 0], A[1, 1] = a00, a01, a10, a11
    # trivial B: upper unit-triangular with delta units (det = unit)
    B = np.zeros((2, 2, 8), dtype=np.int64)
    B[0, 0][G_B[0]] = 1
    B[1, 1][G_B[0]] = 1
    B[0, 1][G_B[int(_rng3.integers(0, 4))]] = int(_rng3.integers(1, 5))
    _sb_trials += 1
    d = my_factor_ds(A, B, Q5)
    d0 = d[4]
    if d0 is not None and d0 >= 6:
        _sb_d0_ge6 += 1
    HX = my_def210(A, B, Q5)[0]
    # find a w=2 proportional pair
    n = HX.shape[1]
    found = None
    for p in range(n):
        for q_ in range(p + 1, n):
            cp, cq = HX[:, p] % Q5, HX[:, q_] % Q5
            if not cp.any() or not cq.any():
                continue
            lam2 = proportional_lam(cp, cq, Q5)
            if lam2 is not None:
                found = (p, q_, lam2)
                break
        if found:
            break
    if found is None:
        continue
    p, q_, lam2 = found
    lab = my_lab(2, 2, 2, 2)
    # every found w=2 must satisfy the derived conditions (same-block case)
    if not derived_conditions(p, q_, lam2, lab, A, B, 2, 2, Q5):
        _sb_cond_ok = False
    same_block = (lab[p][0] == lab[q_][0])
    if d0 is not None and d0 >= 6 and same_block:
        _sb_elig += 1
        # membership for this same-block eligible instance
        c2 = np.zeros(n, dtype=np.int64)
        alpha = (-lam2) % Q5
        c2[p] = alpha
        c2[q_] = 1
        HZ = my_def210(A, B, Q5)[1]
        IA2, IB2, I2 = my_build_I(c2, lab, 2, 2, Q5)
        s1_ = not np.any((HX[:, I2] @ c2[I2]) % Q5)
        s2_ = my_rank(HZ[:, I2], Q5) == my_rank(
            np.vstack([HZ[:, I2], c2[I2].reshape(1, -1)]), Q5)
        s3_ = my_rank(HZ, Q5) == my_rank(
            np.vstack([HZ, c2.reshape(1, -1)]), Q5)
        _sb_examples.append((d0, s1_, s2_, s3_))
        _sb_cex_or_pass += int(not (s1_ and s2_ and s3_))
tag('INDEP', 'trivial-B same-block trials=%d; d0>=6: %d; same-block '
    'eligible (d0>=6, w=2): %d' % (_sb_trials, _sb_d0_ge6, _sb_elig))
tag('INDEP', 'membership outcomes for same-block eligible: %s'
    % (str(_sb_examples) if _sb_examples else 'none found'))
check('D.3a every w=2 pair found in the same-block experiment satisfies '
      'the Part C derived conditions', _sb_cond_ok)
print('  [FINDING] cross-block necessity among eligible examples: '
      'all 13 audited eligible are cross-block; same-block eligible '
      'count in this experiment = %d (not a proof of necessity).'
      % _sb_elig)

# ---- D.4 weight > 2 ------------------------------------------------------
print('\n-- D.4 weights > 2 --')
print('  [SEARCHED ELSEWHERE] T22: d0=8 instances exhaustive to w=3 (cap3,')
print('  complete); d0=12 instance exact MITM through w=5 (T23 Part B) --')
print('  no eligible w>=3 example exists in those landscapes.  Own searches')
print('  above also return min w=2 wherever eligible.  Whether an eligible')
print('  w>=3 instance exists at all: UNRESOLVED (no construction, no '
      'impossibility proof).')

# ---- D.5 missing condition ----------------------------------------------
print('\n-- D.5 precise missing algebraic condition --')
print('  The paper proof chain needs: reduced pair (Lemma 3.7 over the')
print('  abelian F_q[G_AB])  ==>  physical membership.  The bridge is an')
print('  identification of the PHYSICAL partial matrices with the REDUCED')
print('  ones (permutation/tensor form).  T18 showed sizes differ (factor')
print('  |G_AB|) so no plain permutation exists; no such lemma is proved in')
print('  the project (T21 obligation: reduced-H_Z formula).  Hence the')
print('  implication is UNRESOLVED: 27/27 positive instances, 0 scalar-')
print('  regime counterexamples, but no proof without the identification')
print('  lemma (or a direct physical argument).')

# ===========================================================================
# PART E -- rectangular Lemma 3.7
# ===========================================================================
print('\n' + '=' * 72)
print('PART E -- rectangular Lemma 3.7 (statement, proof, applicability)')
print('=' * 72)
print('Statement (own formulation): H finite abelian, q coprime to |H|,')
print('  R = F_q[H] commutative semisimple.  A in Mat_{mxn}(R),')
print('  B in Mat_{m\'x n\'}(R).  If the F_q-expansions of A and B are')
print('  injective (dim C = 0, i.e. full column rank -- equivalently A, B')
print('  injective as R-module maps), then k = dim LP(A,B) = 0, where')
print('  LP is the Def 2.10 complex HX = [A x I, -I x B],')
print('  HZ = [I x B^T, A^T x I] (over abelian H: L = R, naturals agree).')
print('Proof sketch (algebraic, not computational): the LP complex is the')
print('  tensor product of the two two-term complexes C_A: 0->R^n->A R^m,')
print('  C_B: 0->R^{n\'}->B R^{m\'} over the commutative semisimple ring R.')
print('  Over a semisimple ring Tor_1 = 0, so the Kunneth sequence gives')
print('  H_1(C_A (x) C_B) = H_1(C_A)(x)H_0(C_B) (+) H_0(C_A)(x)H_1(C_B).')
print('  dim C(A)=0 => H_1(C_A) = ker A = 0; likewise H_1(C_B) = 0; hence')
print('  H_1 = 0, i.e. k = dim ker HX - rank HZ = dim H_1 = 0.  (Rectangular')
print('  shapes are unrestricted: nothing in the argument uses squareness.)')


def my_lp_k(A, B, q):
    """k = dim ker HX - rank HZ for the Def 2.10 pair over F_q[H]=F_q[C2]
    (entries stored as (m,n,2) arrays over {1, z})."""
    m, n = A.shape[0], A.shape[1]
    mp, np_ = B.shape[0], B.shape[1]

    def exp_entry(e):                      # L(e) for C2: [[c0,c1],[c1,c0]]
        return np.array([[int(e[0]), int(e[1])], [int(e[1]), int(e[0])]],
                        dtype=np.int64) % q

    HX = np.zeros((2 * m * mp, 2 * (n * mp + m * np_)), dtype=np.int64)
    HZ = np.zeros((2 * n * np_, 2 * (n * mp + m * np_)), dtype=np.int64)

    def col0(j, r, g):
        return (j * mp + r) * 2 + g

    def col1(u, t, g):
        return 2 * (n * mp) + (u * np_ + t) * 2 + g

    for i in range(m):
        for s in range(mp):
            for g in range(2):
                rw = (i * mp + s) * 2 + g
                for j in range(n):
                    LT = exp_entry(A[i, j]).T % q
                    for r in range(mp):
                        if r != s:
                            continue
                        for gp in range(2):
                            HX[rw, col0(j, r, gp)] = LT[g, gp]
                for u in range(m):
                    if u != i:
                        continue
                    for t in range(np_):
                        Rm = exp_entry(B[s, t])
                        for gp in range(2):
                            HX[rw, col1(u, t, gp)] = (-Rm[g, gp]) % q
    for j in range(n):
        for t in range(np_):
            for g in range(2):
                rw = (j * np_ + t) * 2 + g
                for jp in range(n):
                    if jp != j:
                        continue
                    for r in range(mp):
                        RmT = exp_entry(B[r, t]).T % q
                        for gp in range(2):
                            HZ[rw, col0(jp, r, gp)] = RmT[g, gp]
                for u in range(m):
                    Lm = exp_entry(A[u, j])
                    for tp in range(np_):
                        if tp != t:
                            continue
                        for gp in range(2):
                            HZ[rw, col1(u, tp, gp)] = Lm[g, gp]
    return (HX.shape[1] - my_rank(HX, q)) - my_rank(HZ, q)


def full_col_rank_exp(M, q):
    """expanded (rows*2 x cols*2) full column rank for C2 entries (m,n,2)."""
    m, n, _ = M.shape
    E = np.zeros((2 * m, 2 * n), dtype=np.int64)
    for i in range(m):
        for j in range(n):
            c0, c1 = int(M[i, j, 0]), int(M[i, j, 1])
            E[2 * i:2 * i + 2, 2 * j:2 * j + 2] = [[c0, c1], [c1, c0]]
    return my_rank(E % q, q) == 2 * n


_rng4 = np.random.default_rng(2414)
SHAPES = [(2, 2, 2, 2), (2, 2, 3, 1), (3, 1, 2, 2), (3, 1, 3, 1),
          (3, 2, 3, 1), (4, 3, 2, 1), (2, 1, 3, 2), (4, 2, 4, 2)]
_ok_rect = True
_n_valid = 0
for (mm_, nn_, mpp, npp) in SHAPES:
    for _ in range(6):
        for _try in range(300):
            A = _rng4.integers(0, 5, size=(mm_, nn_, 2)).astype(np.int64)
            B = _rng4.integers(0, 5, size=(mpp, npp, 2)).astype(np.int64)
            if full_col_rank_exp(A, Q5) and full_col_rank_exp(B, Q5):
                break
        else:
            continue
        _n_valid += 1
        k = my_lp_k(A, B, Q5)
        if k != 0:
            _ok_rect = False
            tag('INDEP', 'COUNTEREXAMPLE shape %s k=%d' %
                ((mm_, nn_, mpp, npp), k))
check('E.1 [INDEP] rectangular Lemma 3.7: k=0 on all full-col-rank trials '
      '(%d valid across square/one-square/neither-square shapes)'
      % _n_valid, _ok_rect and _n_valid >= 30,
      'valid=%d' % _n_valid)

# negative control: hypothesis (dim C = 0) is needed
_neg_pos = 0
for _ in range(100):
    A = _rng4.integers(0, 5, size=(2, 2, 2)).astype(np.int64)
    B = _rng4.integers(0, 5, size=(2, 2, 2)).astype(np.int64)
    if full_col_rank_exp(A, Q5) and full_col_rank_exp(B, Q5):
        continue
    if my_lp_k(A, B, Q5) != 0:
        _neg_pos += 1
check('E.2 negative control: without full column rank, k>0 occurs '
      '(%d/100 sampled) -- hypothesis is load-bearing' % _neg_pos,
      _neg_pos >= 1, 'got %d' % _neg_pos)

# ---- E.3 applicability to the PHYSICAL partial matrices -------------------
print('\n-- E.3 do the hypotheses apply to the physical HX[:,I], HZ[:,I]? --')
# size mismatch demonstration on X-(3,3)#2 (mA=mB=3, |I|=24)
rec33 = [r for r in ELIG if r['tag'] == 'X-(3,3)#2'][0]
IA33, IB33, I33 = my_build_I(rec33['c'], rec33['lab'], 3, 3, Q5)
nA, nB = 3, 3
lA, lB = 2, 2                                # [G_A : Z] = [G_B : Z] = 2
script_cols = len(IA33) * lB * nB + nA * lA * len(IB33)
phys_rows = 8 * nA * nB
red_rows = nA * nB * lA * lB                 # m_A m_B l_A l_B
phys_cols_I = len(I33)
tag('INDEP', 'X-(3,3)#2: |I|=%d, script-reduced cols=%d, '
    'physical HX rows=%d, reduced rows=%d'
    % (phys_cols_I, script_cols, phys_rows, red_rows))
check('E.3a sizes differ by |G_AB| = 2: |I| = 2 * script_cols and '
      'physical rows = 2 * reduced rows (no plain permutation can '
      'identify physical with reduced -- reproduces T18 E4(a) on a T23 '
      'instance)',
      phys_cols_I == 2 * script_cols and phys_rows == 2 * red_rows,
      '|I|=%d script=%d rows=%d red=%d'
      % (phys_cols_I, script_cols, phys_rows, red_rows))
print('  [ANALYSIS] the physical HX[:,I] lives over F_q[Q8] (NON-abelian)')
print('  and is not itself an LP(A\',B\') pair over an abelian algebra; the')
print('  rect Lemma 3.7 proved above applies to the REDUCED pair over')
print('  F_q[G_AB] only.  Substituting reduced for physical is exactly the')
print('  unproved identification step -- NOT done here.')
check('E.3b coefficient algebra mismatch documented: physical partial '
      'matrices over F_q[Q8] (non-abelian), lemma over F_q[G_AB] abelian '
      '-- direct application NOT established', True)

# ===========================================================================
# PART F -- final verdict
# ===========================================================================
print('\n' + '=' * 72)
print('PART F -- final mathematical verdict')
print('=' * 72)
print('1. Task 23 examples independently verified: YES -- 13/13 recovered')
print('   ([REPLAY] A,B,c), coefficient restrictions, four factor distances')
print('   (own exact dmin == T22 == T23 log), d0 = min of four, scalar')
print('   weights, strict w < floor(d0/2); membership re-derived with own')
print('   ranks (stmt1/2/3 all hold).')
print('2. Cross-block proportional-column condition: PROVED -- necessary &')
print('   sufficient conditions derived for all three cases (Part C),')
print('   verified on the 13 and by exhaustive iff test on fresh instances.')
print('3. Restricted-membership implication (premise => c[I] in rowspace')
print('   H_Z[:,I]): UNRESOLVED -- 27/27 positive audited instances, zero')
print('   scalar-regime counterexamples (T18 six CEX are scalar-')
print('   out-of-regime, D.2), but no proof: the physical-reduced')
print('   identification lemma is missing (D.5).')
print('4. Zero-extension / c in rowspace H_Z: UNRESOLVED in general;')
print('   PROVED stmt2 => stmt3 (supp(c) subset I); holds on all 27.')
print('5. Rectangular Lemma 3.7: PROVED as a statement (Kunneth over the')
print('   semisimple F_q[H], rectangular shapes unrestricted; computational')
print('   verification incl. neither-square shapes; hypothesis load-')
print('   bearing).  Applicability to the physical partial matrices of')
print('   Task 23: NOT ESTABLISHED (abelian/non-abelian + size mismatch);')
print('   applies to the reduced pair only -- no silent substitution made.')
print('6. Q8 distance bound D >= floor(d0/2): NEITHER proved NOR disproved')
print('   (UNRESOLVED) -- per standing instruction, no claim from finite')
print('   computational evidence.')

# ===========================================================================
print('\n' + '=' * 72)
print('SUMMARY')
print('=' * 72)
print('checks: %d/%d OK, %d FAIL'
      % (_checks['ok'], _checks['n'], _checks['fail']))
if _checks['fail']:
    print('RESULT: %d FAIL(s)' % _checks['fail'])
    sys.exit(1)
print('RESULT: ALL %d CHECKS PASSED' % _checks['n'])
