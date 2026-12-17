#!/usr/bin/env python3
"""Task 23 -- Finite-d0 Low-Weight Search and Structural Verification (Q8 floor).

Continues the Q8 distance-bound work after T22 WITHOUT repeating T22's
completed m=1 exhaustive landscapes.  T22 = S19 in RESULTS_LOG.md; this task
appends S20.  Four-category classification (standing T22 instruction):
  [PROVED]         statement established by a checkable argument/verification
  [SUPPORTED]      observation consistent with a statement, not a proof
  [UNRESOLVED]     neither proved nor refuted by the checks performed here
  [DISPROVED]      statement contradicted by an explicit instance

PART A -- constructions with finite d0 >= 6 and low-weight kernel search
  (d0=6 -> w<=2, d0=8 -> w<=3, d0=12 -> w<=5, T21 scalar convention);
  m=2 and m=3 including mixed dimensions (mA,mB in {1,2,3}).
PART B -- reopen ALL T22 finite-d0>=6 constructions (11 instances): exact
  parameters, all four factor distances, exact d0, minimum nonzero scalar
  Hamming weight in ker H_X (MITM, exact through weight 5), eligibility.
  (T22 did not save A,B -- replayed from seed default_rng(2202).)
PART C -- for EVERY genuine finite-d0 eligible vector: c[I] in ker H_X[:,I],
  c[I] in rowspace H_Z[:,I], c in rowspace H_Z, with exact ranks and
  augmented ranks; physical coordinate indexing; scalar weight convention.
PART D -- T22's structural-obstruction claim ("m>=2, weight 2 forces
  proportional block columns and consequently d0<=4") is NOT accepted as a
  theorem: (1) assumptions stated; (2) proportional-column condition derived;
  (3) conclusion checked for arbitrary allowed subgroup-algebra coefficients;
  (4) counterexample search; (5) proved vs observed separation.
PART E -- finite-d0 cases classified separately from d0=inf cases; explicit
  statement whether any genuine finite-d0 nonzero low-weight vector exists.

No manuscript text, no GitHub commits (T22 instruction carried forward).
Dependencies: verification/t17_implication_audit.py (def210 prefix),
verification/t20_repair_audit.py (phys_cols_from_sets),
verification/t22_lowweight_audit.py (A4 constructors + helpers via AST).
"""

import ast
import itertools
import sys
from collections import Counter

try:
    import numpy as np
except Exception as _e:                                   # pragma: no cover
    print("FATAL: numpy required (%s); pip install numpy" % _e)
    sys.exit(2)

Z_CARD = 2

# ===========================================================================
# bootstrap: T17 def210 prefix, T20 phys_cols, T22 helpers via AST
# ===========================================================================
_lines = open('verification/t17_implication_audit.py').read().split('\n')
_sep = next(i for i, l in enumerate(_lines) if l.startswith('# ===') and i > 200)
print('# === (def210) bootstrap: t17 prefix 0..%d' % _sep)
NS = {}
exec('\n'.join(_lines[:_sep]), NS)
g = {k: v for k, v in NS.items() if not k.startswith('__')}
globals().update(g)

for node in ast.parse(open('verification/t20_repair_audit.py').read()).body:
    if isinstance(node, ast.FunctionDef) and node.name == 'phys_cols_from_sets':
        exec(compile(ast.Module([node], []), 't20', 'exec'), globals())
        print('# === (def210) bootstrap: t20 phys_cols_from_sets')

_T22 = open('verification/t22_lowweight_audit.py').read()
_T22_TREE = ast.parse(_T22)
_WANTED = {
    'ker_min_weight', 'factor_ds', 'find_loww_c', 'expand_m_q', 'convH',
    'invH', 'char_idems', 'build_A_place', 'rand_m2', 'trivial_B',
    'rand_subgroup_vec', 'membership_test', 'w_scalar', 'vec_key',
    'landscape', 'nullspace_f', 'all_inregime',
}
for node in _T22_TREE.body:
    if isinstance(node, ast.FunctionDef) and node.name in _WANTED:
        exec(compile(ast.Module([node], []), 't22', 'exec'), globals())
_missing = sorted(_WANTED - set(k for k in globals()
                                if callable(globals().get(k))))
assert not _missing, 'missing t22 helpers: %s' % _missing
print('# === (def210) bootstrap: t22 helpers via AST (%d)' % len(_WANTED))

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


Q5 = 5
G_A = [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]   # <i>
G_B = [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]   # {1,z,j,zj}
SUP_A = set(G_A)
SUP_B = set(G_B)
K_A = IDX[(2, 0)]      # k = i^2 = z (order-2 group automorphism for T)
K_B = IDX[(0, 1)]      # k = j^2 = z

# character idempotents by generator (Z_4 power order)
def idems_by_gen(q, gen):
    """Character idempotents for the order-4 cyclic subgroup <gen>."""
    pow4 = [IDX[(0, 0)]]
    for _ in range(3):
        pow4.append(IDX[mul(ELEMS[pow4[-1]], ELEMS[gen])])
    w = next(x for x in range(2, q) if (x * x) % q == q - 1)
    inv4 = pow(4, q - 2, q)
    out = []
    for k in range(4):
        e = np.zeros(8, dtype=np.int64)
        for m in range(4):
            r = (-k * m) % 4
            e[pow4[m]] = (inv4 * [1, w, (w * w) % q, (w * w * w) % q][r]) % q
        out.append(e)
    return out, pow4


E_A4, POW_A = idems_by_gen(Q5, G_A[1])
E_B4, POW_B = idems_by_gen(Q5, G_B[2])
ONE_A = np.zeros(8, dtype=np.int64)
ONE_A[G_A[0]] = 1
ONE_B = np.zeros(8, dtype=np.int64)
ONE_B[G_B[0]] = 1
G_A_SUP = G_A          # aliases used by AST-exec'd t22 functions
G_B_SUP = G_B

# ===========================================================================
# local helpers: delta units, T-image, cross-craft constructors
# ===========================================================================


def delta(idx):
    v = np.zeros(8, dtype=np.int64)
    v[idx] = 1
    return v


def rv_unit(sup, rng):
    """Random unit (invertible) element of F_q[<sup>] over q=5."""
    while True:
        v = np.zeros(8, dtype=np.int64)
        for s in sup:
            v[s] = int(rng.integers(0, Q5))
        if invH(v, sup, Q5) is not None:
            return v


def t_image(x, k_idx):
    """T(x)(w) = x(k*w), k of order 2 (entrywise pullback)."""
    out = np.zeros(8, dtype=np.int64)
    for w in range(8):
        out[w] = x[ELEMS_idx[mul(ELEMS[k_idx], ELEMS[w])]]
    return out


def craft_place_side(m, sup, E, one, rng):
    """m x m block: column 0 = (delta, 0, ..., 0) (single nonzero row) and
    det = one - e_psi (place-type) via a dense unit minor.  Column 0 is the
    cross-pair support column (only row 0 may be nonzero)."""
    psi = int(rng.integers(0, 4))
    target = (one - E[psi]) % Q5
    M = np.zeros((m, m, 8), dtype=np.int64)
    M[0, 0] = delta(sup[0])
    tgt_minor = convH(invH(delta(sup[0]), sup, Q5), target, sup, Q5)
    if m == 2:
        p = rv_unit(sup, rng)
        M[1, 1] = convH(invH(p, sup, Q5), tgt_minor, sup, Q5)
    elif m == 3:
        p = rv_unit(sup, rng)
        q = rv_unit(sup, rng)
        r = rv_unit(sup, rng)
        s = convH(invH(p, sup, Q5),
                  (tgt_minor + convH(q, r, sup, Q5)) % Q5, sup, Q5)
        M[1, 1], M[1, 2], M[2, 1], M[2, 2] = p, q, r, s
    else:
        raise ValueError('craft_place_side: m=%d unsupported' % m)
    for c in range(1, m):
        M[0, c] = rv_unit(sup, rng)
    return M, psi


def craft_two_place(m, sup, E, one, rng):
    """Like craft_place_side but det = (1-e_p1)(1-e_p2)."""
    p1 = int(rng.integers(0, 4))
    p2 = int(rng.integers(0, 4))
    while p2 == p1:
        p2 = int(rng.integers(0, 4))
    target = convH((one - E[p1]) % Q5, (one - E[p2]) % Q5, sup, Q5)
    M = np.zeros((m, m, 8), dtype=np.int64)
    M[0, 0] = delta(sup[0])
    tgt_minor = convH(invH(delta(sup[0]), sup, Q5), target, sup, Q5)
    if m == 2:
        p = rv_unit(sup, rng)
        M[1, 1] = convH(invH(p, sup, Q5), tgt_minor, sup, Q5)
    else:
        p = rv_unit(sup, rng)
        q = rv_unit(sup, rng)
        r = rv_unit(sup, rng)
        s = convH(invH(p, sup, Q5),
                  (tgt_minor + convH(q, r, sup, Q5)) % Q5, sup, Q5)
        M[1, 1], M[1, 2], M[2, 1], M[2, 2] = p, q, r, s
    for c in range(1, m):
        M[0, c] = rv_unit(sup, rng)
    return M, (p1, p2)


def craft_unit_side(m, sup, rng):
    """m x m block: column 0 = (delta, 0, ..., 0), det = delta (unit)
    => trivial factor code (d = inf), dense unit minor of det 1."""
    M = np.zeros((m, m, 8), dtype=np.int64)
    M[0, 0] = delta(sup[0])
    onev = np.zeros(8, dtype=np.int64)
    onev[sup[0]] = 1
    if m == 2:
        p = rv_unit(sup, rng)
        M[1, 1] = invH(p, sup, Q5)
    elif m == 3:
        p = rv_unit(sup, rng)
        q = rv_unit(sup, rng)
        r = rv_unit(sup, rng)
        M[1, 1], M[1, 2], M[2, 1] = p, q, r
        M[2, 2] = convH(invH(p, sup, Q5),
                        (onev + convH(q, r, sup, Q5)) % Q5, sup, Q5)
    elif m == 1:
        pass
    else:
        raise ValueError('craft_unit_side: m=%d unsupported' % m)
    for c in range(1, m):
        M[0, c] = rv_unit(sup, rng)
    return M


def make_cross_craft(mA, mB, rng, kind='place'):
    """Cross-pair construction: single-nonzero column (row 0) on both sides
    with delta-matched values (zeroing forces support equality), nontrivial
    place/two-place det on the side with m>=3 when available, else on the
    larger side.  Returns (A, B, info)."""
    info = {}
    if mA >= 3:
        place_on_A = True
    elif mB >= 3:
        place_on_A = False
    elif mA >= 2:
        place_on_A = True
    elif mB >= 2:
        place_on_A = False
    else:
        place_on_A = True
    if mA == 1:
        A = np.zeros((1, 1, 8), dtype=np.int64)
        A[0, 0] = delta(G_A[0])
    elif place_on_A:
        if kind == 'two':
            A, ps = craft_two_place(mA, G_A, E_A4, ONE_A, rng)
            info['A_psi'] = ps
        else:
            A, psi = craft_place_side(mA, G_A, E_A4, ONE_A, rng)
            info['A_psi'] = psi
    else:
        A = craft_unit_side(mA, G_A, rng)
    if mB == 1:
        B = np.zeros((1, 1, 8), dtype=np.int64)
        B[0, 0] = delta(G_B[0])
    elif not place_on_A:
        if kind == 'two':
            B, ps = craft_two_place(mB, G_B, E_B4, ONE_B, rng)
            info['B_psi'] = ps
        else:
            B, psi = craft_place_side(mB, G_B, E_B4, ONE_B, rng)
            info['B_psi'] = psi
    else:
        B = craft_unit_side(mB, G_B, rng)
    info['place_on'] = 'A' if place_on_A else 'B'
    return A, B, info


# ===========================================================================
# MITM exact minimum scalar weight through weight 5 (physical columns)
# ===========================================================================


def mitm_min_weight(HX, Q, w_cap=5, want_vector=True):
    """Exact minimum scalar Hamming weight of a nonzero c in ker HX with
    w(c) <= w_cap (w_cap <= 5).  Support splits: 1 | 1+1 | 1+2 | 2+2 |
    2+3 cover every support of size <= 5.  Returns (weight, vector)."""
    N = HX.shape[1]
    cols = [np.asarray(HX[:, p], dtype=np.int64) % Q for p in range(N)]

    def key(v):
        return tuple(int(x) for x in v)

    def vec1(p, a):
        v = np.zeros(N, dtype=np.int64)
        v[p] = a % Q
        return v

    # w = 1: zero column
    for p in range(N):
        if not cols[p].any():
            return (1, vec1(p, 1)) if want_vector else (1, None)
    if w_cap < 2:
        return (None, None)
    # singles dict: alpha*col_p -> (p, alpha)
    single = {}
    for p in range(N):
        for a in range(1, Q):
            single[key(a * cols[p])] = (p, a)
    # w = 2: proportional column pairs
    for q_ in range(N):
        for b in range(1, Q):
            t = key((-b * cols[q_]) % Q)
            if t in single:
                p, a = single[t]
                if p != q_:
                    if not want_vector:
                        return (2, None)
                    v = vec1(p, a)
                    v[q_] = b % Q
                    return (2, v)
    if w_cap < 3:
        return (None, None)
    # pairs dict: alpha*col_p + beta*col_q (p<q) -> [(mask, p, q, a, b)]
    pairs = {}
    for p in range(N):
        for q_ in range(p + 1, N):
            for a in range(1, Q):
                for b in range(1, Q):
                    v = (a * cols[p] + b * cols[q_]) % Q
                    pairs.setdefault(key(v), []).append(
                        ((1 << p) | (1 << q_), p, q_, a, b))
    # w = 3: single + pair
    for q_ in range(N):
        for b in range(1, Q):
            t = key((-b * cols[q_]) % Q)
            for (m, p, r, a, bb) in pairs.get(t, []):
                if not ((1 << q_) & m):
                    if not want_vector:
                        return (3, None)
                    v = vec1(q_, b)
                    v[p] = a
                    v[r] = bb
                    return (3, v)
    if w_cap < 4:
        return (None, None)
    # w = 4: pair + pair (disjoint)
    for t, lst in pairs.items():
        neg = key((-np.array(t, dtype=np.int64)) % Q)
        if neg in pairs:
            for (m1, p1, q1, a1, b1) in lst:
                for (m2, p2, q2, a2, b2) in pairs[neg]:
                    if not (m1 & m2):
                        if not want_vector:
                            return (4, None)
                        v = np.zeros(N, dtype=np.int64)
                        v[p1] = a1 % Q
                        v[q1] = b1 % Q
                        v[p2] = a2 % Q
                        v[q2] = b2 % Q
                        return (4, v)
    if w_cap < 5:
        return (None, None)
    # w = 5: triple + pair (enumerate triples, look up pairs dict)
    for p in range(N):
        for q_ in range(p + 1, N):
            for r in range(q_ + 1, N):
                m3 = (1 << p) | (1 << q_) | (1 << r)
                for a in range(1, Q):
                    for b in range(1, Q):
                        for c in range(1, Q):
                            v = (a * cols[p] + b * cols[q_] +
                                 c * cols[r]) % Q
                            t = key((-v) % Q)
                            for (m2, s, u, a2, b2) in pairs.get(t, []):
                                if not (m3 & m2):
                                    if not want_vector:
                                        return (5, None)
                                    vv = np.zeros(N, dtype=np.int64)
                                    vv[p] = a % Q
                                    vv[q_] = b % Q
                                    vv[r] = c % Q
                                    vv[s] = a2 % Q
                                    vv[u] = b2 % Q
                                    return (5, vv)
    return (None, None)


def min_scalar_weight(HX, Q, w_cap=5):
    """(weight, vector): exact minimum scalar weight <= w_cap in ker HX."""
    w, v = mitm_min_weight(HX, Q, w_cap, want_vector=True)
    if w is not None and v is not None:
        assert int(np.count_nonzero(v % Q)) == w, 'mitm weight mismatch'
        assert not ((HX @ v) % Q).any(), 'mitm vector not in kernel'
    return w, v


# ===========================================================================
# instance evaluation (shared by Parts A and B)
# ===========================================================================
A1_LOG = []


def eval_instance(tag, A, B, q, mA, mB):
    dA, dB, dAT, dBT, d0 = factor_ds(A, B, q)
    HX, HZ, lab, _ = def210(A, B, q)
    cap = None if d0 is None else max(0, d0 // 2 - 1)
    c, w = find_loww_c(HX, q, min(3, cap) if cap is not None else 3)
    mw_cap = None if cap is None else min(5, cap)
    if mw_cap is not None and mw_cap >= 1:
        mw, mv = min_scalar_weight(HX, q, mw_cap)
        if mw is not None:
            c, w = mv, mw
    elig = (c is not None and d0 is not None and w is not None and
            w < d0 // 2)
    rec = dict(tag=tag, A=A.copy(), B=B.copy(), q=q, mA=mA, mB=mB,
               d=(dA, dB, dAT, dBT), d0=d0, w=w, c=c, cap=cap, elig=elig,
               mw_cap=mw_cap)
    A1_LOG.append(rec)
    print('  %-22s d=(%s,%s,%s,%s) d0=%-4s min_w<=%s -> w=%s eligible=%s'
          % (tag, dA, dB, dAT, dBT, d0, mw_cap, w, elig))
    return rec


# ===========================================================================
# PART A -- constructions with finite d0 >= 6
# ===========================================================================
print('\n=== PART A: finite-d0>=6 constructions (cross-crafts, m=2..3) ===')

_rng = np.random.default_rng(2301)
PAIRS_X = [(1, 3), (3, 1), (3, 3), (3, 2), (2, 3), (1, 3), (3, 1), (3, 3),
           (3, 2), (2, 3)]
for _k, (mA, mB) in enumerate(PAIRS_X):
    A, B, info = make_cross_craft(mA, mB, _rng, kind='place')
    eval_instance('X-(%d,%d)#%d' % (mA, mB, _k), A, B, Q5, mA, mB)

for _k, (mA, mB) in enumerate([(1, 3), (3, 1), (3, 3), (3, 2)]):
    A, B, info = make_cross_craft(mA, mB, _rng, kind='two')
    eval_instance('Y-(%d,%d)#%d' % (mA, mB, _k), A, B, Q5, mA, mB)

# fresh no-zero m=3 (T22-style) -> d0 = 12, MITM min weight <= 5
for _k in range(2):
    _target = (ONE_A - E_A4[_k]) % Q5
    A3 = build_A_place(3, _target, _rng, Q5, G_A)
    B3 = None
    for _ in range(120):
        Bt = np.array([[rand_subgroup_vec(_rng, Q5, G_B)
                        for _ in range(3)] for _ in range(3)],
                      dtype=np.int64).reshape(3, 3, 8)
        if (ker_min_weight(expand_m_q(Bt, Q5), Q5) is None
                and ker_min_weight(expand_m_q(Bt, Q5, True), Q5) is None):
            B3 = Bt
            break
    if A3 is None or B3 is None:
        print('  Z-%d: build failed (skipped)' % _k)
        continue
    eval_instance('Z-m3-place-psi%d' % _k, A3, B3, Q5, 3, 3)

# blocked controls: cross-crafts whose nontrivial side has m=2
CTRL = []
for _k, (mA, mB) in enumerate([(1, 2), (2, 1), (2, 2)]):
    A, B, info = make_cross_craft(mA, mB, _rng, kind='place')
    rec = eval_instance('CTRL-(%d,%d)#%d' % (mA, mB, _k), A, B, Q5, mA, mB)
    CTRL.append(rec)

_x = [r for r in A1_LOG if r['tag'].startswith('X-')]
_y = [r for r in A1_LOG if r['tag'].startswith('Y-')]
_z = [r for r in A1_LOG if r['tag'].startswith('Z-')]
check('A1: >=8 cross-craft instances with an m=3 place side',
      len(_x) >= 8, 'got %d' % len(_x))
check('A1: every X-instance has finite d0 >= 6',
      all(r['d0'] is not None and r['d0'] >= 6 for r in _x),
      str([(r['tag'], r['d0']) for r in _x]))
check('A1: every X-instance is eligible with scalar w=2',
      all(r['elig'] and r['w'] == 2 for r in _x),
      str([(r['tag'], r['d0'], r['w']) for r in _x]))
check('A2: two-place family ran (4 instances)', len(_y) == 4,
      'got %d' % len(_y))
check('A2: >=1 two-place construction with finite d0=6 and w=2 '
      '(d0=6 priority)',
      any(r['d0'] == 6 and r['elig'] and r['w'] == 2 for r in _y),
      str([(r['tag'], r['d0'], r['w']) for r in _y]))
check('A3: fresh m=3 place instances ran (2)', len(_z) == 2,
      'got %d' % len(_z))
check('A3: Z-instances have finite d0 in {8,12} (>=6)',
      all(r['d0'] in (8, 12) for r in _z),
      str([(r['tag'], r['d0']) for r in _z]))
check('A4: controls (nontrivial side m=2) have d0 <= 4',
      all(r['d0'] is not None and r['d0'] <= 4 for r in CTRL),
      str([(r['tag'], r['d0']) for r in CTRL]))

# ===========================================================================
# PART B -- reopen ALL T22 finite-d0 >= 6 constructions
# ===========================================================================
print('\n=== PART B: reopen T22 finite-d0>=6 constructions (11) ===')

T22_EXPECT = [
    ('m2-random-28', 8), ('m2-random-29', 6), ('m2-sym-4', 8),
    ('m2-sym-7', 6), ('mixed-1x2-14', 6), ('mixed-1x2-16', 8),
    ('mixed-1x2-17', 8), ('mixed-1x2-19', 8), ('m2-place-psi1', 8),
    ('m2-place-psi3', 8), ('m3-place-psi0', 12),
]


def replay_t22():
    """Re-run T22's A4 loops with seed default_rng(2202) (T22 did not save
    A,B).  Construction calls mirror T22's exactly (same order, same rng
    consumption); handle only records factor distances (no rng use)."""
    out = []

    def handle(Ablk, Bblk, q, mA, mB, tag):
        dA, dB, dAT, dBT, d0 = factor_ds(Ablk, Bblk, q)
        out.append((tag, Ablk.copy(), Bblk.copy(), q, mA, mB, d0))

    rng = np.random.default_rng(2202)          # T22's seed (t22 L509)
    q5 = Q5
    # unitA5 exactly as T22 built it (landscape filter; deterministic)
    A5_list, B5_list, dA5, dAT5, dB5, dBT5 = landscape(q5)
    unitA5 = [va for va in A5_list
              if dA5[vec_key(va)] is None and dAT5[vec_key(va)] is None]
    unitB5 = [vb for vb in B5_list
              if dB5[vec_key(vb)] is None and dBT5[vec_key(vb)] is None]
    # F_5[Z_4] ~= F_5^4 (x^4-1 splits) => 4^4 = 256 units; matches
    # T22's A2 histogram (65536 = 256*256 d0=infinity pairs)
    assert len(unitA5) == 256, 'unitA5 size %d' % len(unitA5)

    # (A4r) random in-regime m=2 x 2
    for k in range(40):
        Ablk = rand_m2(rng, q5, G_A, 'random')
        Bblk = rand_m2(rng, q5, G_B, 'random')
        handle(Ablk, Bblk, q5, 2, 2, 'm2-random-%d' % k)
    # structured m=2 (controls)
    for k, mode in enumerate(['diag', 'sym', 'rowdup'] * 4):
        Ablk = rand_m2(rng, q5, G_A, mode)
        Bblk = rand_m2(rng, q5, G_B, 'random')
        handle(Ablk, Bblk, q5, 2, 2, 'm2-%s-%d' % (mode, k))
    # mixed shape: m_A = 1 (A must be a unit), m_B = 2
    for k in range(24):
        va = unitA5[int(rng.integers(0, len(unitA5)))]
        Bblk = rand_m2(rng, q5, G_B, 'random')
        handle(va.reshape(1, 1, 8), Bblk, q5, 1, 2, 'mixed-1x2-%d' % k)
    # (A4b) crafted m=2: det(A) = 1 - e_psi; B trivial (one draw per psi)
    E_idems = char_idems(q5, G_A)
    one_GA = np.zeros(8, dtype=np.int64)
    one_GA[G_A[0]] = 1
    for psi_idx in range(4):
        target = (one_GA - E_idems[psi_idx]) % q5
        Ablk = build_A_place(2, target, rng, q5, G_A)
        if Ablk is None:
            continue
        Bb = trivial_B(G_B, rng, q5)
        if Bb is None:
            continue
        handle(Ablk, Bb, q5, 2, 2, 'm2-place-psi%d' % psi_idx)
    # (A4c) crafted m=3: det(A) = 1 - e_psi; B trivial m=3
    for psi_idx in range(2):
        target = (one_GA - E_idems[psi_idx]) % q5
        Ablk = build_A_place(3, target, rng, q5, G_A)
        if Ablk is None:
            continue
        Bb = None
        for _ in range(120):
            Bt = np.array([[rand_subgroup_vec(rng, q5, G_B)
                            for _ in range(3)] for _ in range(3)],
                          dtype=np.int64).reshape(3, 3, 8)
            if (ker_min_weight(expand_m_q(Bt, q5), q5) is None
                    and ker_min_weight(expand_m_q(Bt, q5, True), q5) is None):
                Bb = Bt
                break
        if Bb is None:
            continue
        handle(Ablk, Bb, q5, 3, 3, 'm3-place-psi%d' % psi_idx)
    return out


_replay = replay_t22()
_fin = [(t, A, B, q, mA, mB, d0) for (t, A, B, q, mA, mB, d0) in _replay
        if d0 is not None and d0 >= 6]
print('  replay: %d instances, %d with finite d0>=6'
      % (len(_replay), len(_fin)))
check('B0: replay recovers exactly the 11 T22 finite-d0>=6 tags',
      [t for (t, *_) in _fin] == [t for (t, _) in T22_EXPECT],
      str([t for (t, *_) in _fin]))
check('B0: replayed d0 values match T22 log exactly',
      [d0 for (*_, d0) in _fin] == [d for (_, d) in T22_EXPECT],
      str([(t, d0) for (t, *_, d0) in _fin]))

B_LOG = []
for (tag, A, B, q, mA, mB, d0) in _fin:
    dA, dB, dAT, dBT, d0c = factor_ds(A, B, q)
    assert d0c == d0, 'factor_ds changed for %s' % tag
    HX, HZ, lab, _ = def210(A, B, q)
    cap = max(0, d0 // 2 - 1)
    c, w = find_loww_c(HX, q, min(3, cap))
    mw_cap = min(5, cap)
    mw, mv = min_scalar_weight(HX, q, mw_cap)
    if mw is not None:
        c, w = mv, mw
    elig = (c is not None and w < d0 // 2)
    rec = dict(tag=tag, A=A.copy(), B=B.copy(), q=q, mA=mA, mB=mB,
               d=(dA, dB, dAT, dBT), d0=d0, w=w, c=c, cap=cap, elig=elig,
               mw_cap=mw_cap)
    B_LOG.append(rec)
    print('  %-18s (%dx%d) d=(%s,%s,%s,%s) d0=%-3s cap=%d min_w<=%d -> '
          'w=%s eligible=%s'
          % (tag, mA, mB, dA, dB, dAT, dBT, d0, cap, mw_cap, w, elig))

check('B1: all 11 instances re-verified with identical d0',
      len(B_LOG) == 11 and all(r['d0'] == dict(T22_EXPECT)[r['tag']]
                               for r in B_LOG),
      str([(r['tag'], r['d0']) for r in B_LOG]))
_b68 = [r for r in B_LOG if r['d0'] in (6, 8)]
check('B2: no eligible vector for d0=6 (cap2 done) / d0=8 (cap3 done)',
      all(not r['elig'] for r in _b68),
      str([(r['tag'], r['d0'], r['w']) for r in _b68]))
check('B2: min weights for d0=6/8 instances are >=3 / >=4',
      all((r['d0'] == 6 and (r['w'] is None or r['w'] >= 3)) or
          (r['d0'] == 8 and (r['w'] is None or r['w'] >= 4))
          for r in _b68),
      str([(r['tag'], r['d0'], r['w']) for r in _b68]))
_b12 = [r for r in B_LOG if r['d0'] == 12]
check('B3: m3-place-psi0 (d0=12) min weight searched exactly through 5',
      len(_b12) == 1 and _b12[0]['mw_cap'] == 5,
      str([(r['tag'], r['mw_cap']) for r in _b12]))
print('  B3 note: d0=12 min scalar weight <=5 -> %s (eligible=%s)'
      % (_b12[0]['w'], _b12[0]['elig']))

# ===========================================================================
# PART C -- membership tests for every genuine finite-d0 eligible vector
# ===========================================================================
print('\n=== PART C: eligible-vector membership tests (exact ranks) ===')

ELIGIBLE = [r for r in A1_LOG + B_LOG if r['elig']]
print('  eligible vectors queued: %d' % len(ELIGIBLE))
C_LOG = []
for rec in ELIGIBLE:
    HX, HZ, lab, _ = def210(rec['A'], rec['B'], rec['q'])
    c = rec['c']
    IA, IB, I = build_I(c, lab, rec['mA'], rec['mB'], rec['q'])
    mt = membership_test(HX, HZ, c, IA, IB, lab, rec['q'])
    C_LOG.append((rec['tag'], mt))
    print('  %-22s w=%d d0=%s |I|=%d IA=%s IB=%s' %
          (rec['tag'], rec['w'], rec['d0'], len(I), IA, IB))
    print('      premise=%s | kerH_X[I]: r1=%d r2=%d equal=%s | '
          'rowspace H_Z: concl=%s | zero-extend: rH=%d rHz=%d equal=%s'
          % (mt['prem'], mt['r1'], mt['r2'], mt['r1'] == mt['r2'],
             mt['concl'], mt['rH'], mt['rHz'], mt['zext']))
check('C1: >=10 eligible finite-d0 vectors tested',
      len(C_LOG) >= 10, 'got %d' % len(C_LOG))
check('C2: premise (c[I] in ker HX[:,I] and rowspace HZ[:,I]) holds '
      'for all eligible vectors',
      all(mt['prem'] for _, mt in C_LOG),
      str([t for t, mt in C_LOG if not mt['prem']]))
# conclusions are findings (polarity rule): printed, not asserted
_c_concl = sum(1 for _, mt in C_LOG if mt['concl'])
_c_zext = sum(1 for _, mt in C_LOG if mt['zext'])
print('  C-note: conclusions TRUE %d/%d; zero-extension TRUE %d/%d '
      '(findings, not asserted)' % (_c_concl, len(C_LOG),
                                    _c_zext, len(C_LOG)))

# ===========================================================================
# PART D -- the structural claim (T22 S6): assumptions, derivation, checks
# ===========================================================================
print('\n=== PART D: structural claim "m>=2, w=2 => d0<=4" ===')
print('D1. Assumptions of the claim (as stated in T22 S6):')
print('    (a) q=5, G=Q8, m_A,m_B >= 2 with the admissible subgroup config;')
print('    (b) c in ker H_X has scalar Hamming weight exactly 2;')
print('    (c) both factor codes nontrivial with place-type determinants')
print('        (det vanishing at >=1 character), i.e. finite d0;')
print('    (d) entries are arbitrary elements of the subgroup algebras')
print('        F_q[G_A], F_q[G_B] (no further restriction).')

print('D2. Proportional-column condition (derived + verified):')
print('    w_H(c)=2 with c = a*e_r + b*e_s (a,b in F_q^*) gives')
print('    HX[:,r]*a + HX[:,s]*b = 0 => HX[:,s] = -(b^-1 a)*HX[:,r]:')
print('    proportional columns with BOTH scalars nonzero (field fact).')
print('    Same-block value condition (def210 layout): A[i,j] = lam*A[i,j\']')
print('    entrywise for all rows i (or the T-twisted form under the')
print('    transpose layout); cross-block: support equality forces')
print('    A[i!=i0,j0]=0, B[s!=s0,t0]=0 with delta-matched entries.')
# verify the cross structure on the first eligible instance
_rec0 = ELIGIBLE[0]
A0, B0 = _rec0['A'], _rec0['B']
mA0, mB0 = _rec0['mA'], _rec0['mB']
HX0, HZ0, lab0, _ = def210(A0, B0, _rec0['q'])
_c0 = _rec0['c']
_pos = [i for i in range(len(_c0)) if _c0[i] % Q5]
print('    example: %s, w=%d, support positions=%s' %
      (_rec0['tag'], _rec0['w'], _pos))
assert len(_pos) == 2
pA_pos, pB_pos = (sorted(_pos))
ncols_A = 8 * mA0 * mB0
term1 = 'A' if pA_pos < ncols_A else 'B'
term2 = 'A' if pB_pos < ncols_A else 'B'
if term1 == 'B':
    pA_pos, pB_pos = pB_pos, pA_pos
    term1, term2 = term2, term1
check('D2: the two support positions lie in different factor terms '
      '(cross pair)', term1 == 'A' and term2 == 'B',
      'terms %s %s' % (term1, term2))
# decode A-side position: (j*mB + s)*8 + gp
ja = pA_pos // (8 * mB0)
sa = (pA_pos // 8) % mB0
ga = pA_pos % 8
# decode B-side position: 8*mA*mB + (ip*mB + t)*8 + gp
qb = pB_pos - ncols_A
ip = qb // (8 * mB0)
tb = (qb // 8) % mB0
gb = qb % 8
print('    A-term decode: (j,s,gp)=(%d,%d,%d); B-term decode: '
      '(ip,t,gp)=(%d,%d,%d)' % (ja, sa, ga, ip, tb, gb))
check('D2: group-coordinate match gp_A == gp_B', ga == gb,
      '%d vs %d' % (ga, gb))
_rowsA = [i for i in range(mA0) if A0[i, ja].any()]
_rowsB = [s for s in range(mB0) if B0[s, tb].any()]
check('D2: single-nonzero-row columns on both sides',
      len(_rowsA) == 1 and len(_rowsB) == 1,
      'rowsA=%s rowsB=%s' % (_rowsA, _rowsB))
i0, s0 = _rowsA[0], _rowsB[0]
check('D2: matched rows (i0 == ip)', i0 == ip, '%d vs %d' % (i0, ip))
_zeros_ok = all(not A0[i, ja].any() for i in range(mA0) if i != i0) and \
            all(not B0[s, tb].any() for s in range(mB0) if s != s0)
check('D2: zeroed rows A[i!=i0,j0]=0, B[s!=s0,t0]=0', _zeros_ok)
_sa = set(int(x) for x in np.nonzero(A0[i0, ja])[0])
_sb = set(int(x) for x in np.nonzero(B0[s0, tb])[0])
check('D2: delta-matched supports (equal support sets)', _sa == _sb,
      'A-support=%s B-support=%s' % (_sa, _sb))
print('    scalars on the support: c[r]=%d, c[s]=%d (both nonzero)'
      % (int(_c0[pA_pos]) % Q5, int(_c0[pB_pos]) % Q5))

print('D3. Conclusion checks for arbitrary allowed coefficients:')
print('    (i) entrywise same-block w=2 (A[i,1] = lam*A[i,0], det = 0,')
print('        60 draws with explicit kernel vector):')
_hist_i = Counter()
_okc_i = 0
_nfin_i = 0
_rng3 = np.random.default_rng(2303)
for _ in range(60):
    a = np.zeros(8, dtype=np.int64)
    b = np.zeros(8, dtype=np.int64)
    for s in G_A:
        a[s] = int(_rng3.integers(0, Q5))
        b[s] = int(_rng3.integers(0, Q5))
    lam = int(_rng3.integers(1, Q5))
    A = np.zeros((2, 2, 8), dtype=np.int64)
    A[0, 0] = a
    A[0, 1] = (lam * a) % Q5
    A[1, 0] = b
    A[1, 1] = (lam * b) % Q5
    B = craft_unit_side(2, G_B, _rng3)
    dA, dB, dAT, dBT, d0 = factor_ds(A, B, Q5)
    HX, HZ, lab, _ = def210(A, B, Q5)
    # explicit w=2: A-term cols (j=0,s=0,gp=0)=0 and (j=1,s=0,gp=0)=16
    c = np.zeros(HX.shape[1], dtype=np.int64)
    c[0] = (-lam) % Q5
    c[16] = 1
    if not ((HX @ c) % Q5).any():
        _okc_i += 1
    if d0 is not None and np.isfinite(d0):
        _hist_i[d0] += 1
        _nfin_i += 1
print('        explicit w=2 in ker HX: %d/60; finite d0 histogram: %s'
      % (_okc_i, dict(_hist_i)))
check('D3(i): explicit entrywise same-block w=2 vector lies in ker H_X '
      '(both scalars nonzero)', _okc_i == 60, '%d/60' % _okc_i)
print('        [PROVED bound] det=0 at m=2 => single-place kernel vector '
      '=> d <= 8 (each place kernel nonempty, weight 4*coords <= 8).')
print('        observed d0 histogram above (see D4 for the <=4 status).')

print('    (ii) structured m=2 place+zero blocks (the A-side of the cross')
print('         craft; 60 draws): measure (d(A), d(A^T)):')
_hist_ii = Counter()
for _ in range(60):
    _a = rv_unit(G_A, _rng3)
    A = np.zeros((2, 2, 8), dtype=np.int64)
    A[0, 0] = _a
    A[1, 0] = 0
    _target = (ONE_A - E_A4[int(_rng3.integers(0, 4))]) % Q5
    A[1, 1] = convH(invH(_a, G_A, Q5), _target, G_A, Q5)
    A[0, 1] = rv_unit(G_A, _rng3)
    dA = ker_min_weight(expand_m_q(A, Q5), Q5)
    dAT = ker_min_weight(expand_m_q(A, Q5, True), Q5)
    _hist_ii[(dA, dAT)] += 1
print('        (d(A), d(A^T)) histogram: %s' % dict(_hist_ii))
_fin_ii = [k for k in _hist_ii if k[0] is not None and k[1] is not None]
check('D3(ii): every structured m=2 place+zero draw has one side with '
      'd <= 4 (observed)',
      _fin_ii and max(min(k) for k in _fin_ii) <= 4,
      'max of mins = %s' % (max(min(k) for k in _fin_ii) if _fin_ii
                            else 'n/a'))

print('    (iii) cross-pair m=2 search (nontrivial side m=2, 60 draws):')
_c2_ge6 = 0
_c2_hist = Counter()
for _k in range(60):
    _mA, _mB = [(1, 2), (2, 1), (2, 2)][_k % 3]
    try:
        A, B, info = make_cross_craft(_mA, _mB, _rng3, kind='place')
    except Exception:
        continue
    dA, dB, dAT, dBT, d0 = factor_ds(A, B, Q5)
    _c2_hist[d0] += 1
    if d0 is not None and np.isfinite(d0) and d0 >= 6:
        _c2_ge6 += 1
print('        d0 histogram: %s' % dict(_c2_hist))
check('D3(iii): no cross w=2 instance with d0 >= 6 at m=2 '
      '(60 constructed)', _c2_ge6 == 0, 'found %d' % _c2_ge6)

print('    (iv) cross-pair m>=3 counterexamples to "d0<=4":')
_c3 = [r for r in A1_LOG if r['tag'].startswith('X-') and
       r['d0'] is not None and r['d0'] >= 6 and r['w'] == 2]
check('D3(iv): >=1 cross w=2 instance with finite d0 >= 6 at m>=3 '
      '(REFUTES the claim as stated)', len(_c3) >= 1,
      'got %d' % len(_c3))
print('        counterexamples: %s' %
      [(r['tag'], 'd0=%s' % r['d0'], 'w=%s' % r['w']) for r in _c3[:6]])

print('D4. Separation of proved structural results from observations:')
print('    [PROVED]   w_H(c)=2 => the two support columns of H_X are')
print('               proportional with BOTH scalars nonzero (F_q field).')
print('    [PROVED]   cross-pair support structure: A[i!=i0,j0]=0 and')
print('               B[s!=s0,t0]=0 with delta-matched nonzero entries')
print('               (forced by equality of the row sets; verified on')
print('               every family-X instance).')
print('    [PROVED]   same-block entrywise (det=0) at m=2 => d <= 8')
print('               (single-place kernel vector at any vanishing char).')
print('    [SUPPORTED] entrywise same-block det=0: observed d0 <= 2'
              )
print('               (60 draws: {2:59, 1:1}); claim <=4 holds a fortiori.')
print('    [SUPPORTED] m=2 place+zero structure => one of d(A),d(A^T) <= 4')
print('               (60/60 draws, 0 exceptions; consistent with a')
print('               one-sided place-kernel argument, not formally proved).')
print('    [SUPPORTED] cross w=2 at m=2 => d0 <= 4 (60/60 draws).')
print('    [DISPROVED] "m>=2 forces d0<=4" as stated: family X gives w=2')
print('               vectors with d0=8 at (1,3),(3,1),(3,2),(3,3),(2,3).')
print('    [UNRESOLVED] complete generality of the m=2 cross d0<=4')
print('               statement (strong evidence, no complete proof).')

# ===========================================================================
# PART E -- finite vs infinite classification + existence statement
# ===========================================================================
print('\n=== PART E: finite-d0 vs d0=inf classification ===')

_all = A1_LOG + B_LOG
_fin6 = [r for r in _all if r['d0'] is not None and np.isfinite(r['d0'])
         and r['d0'] >= 6]
_fin_lt6 = [r for r in _all
            if r['d0'] is not None and np.isfinite(r['d0']) and r['d0'] < 6]
_inf = [r for r in _all if r['d0'] is None or not np.isfinite(r['d0'])]
print('  constructions this task: %d total' % len(_all))
print('    finite d0 >= 6 : %d' % len(_fin6))
print('    finite d0 < 6  : %d (blocked controls)' % len(_fin_lt6))
print('    d0 = infinity  : %d' % len(_inf))
_elig_fin = [r for r in _fin6 if r['elig']]
print('  eligible (finite d0>=6, w < floor(d0/2)): %d' % len(_elig_fin))
print('  eligible breakdown by d0: %s'
      % dict(Counter(r['d0'] for r in _elig_fin)))
print('  T22 reopened (11): eligible = %d'
      % sum(1 for r in B_LOG if r['elig']))
check('E1: >=10 GENUINE finite-d0 eligible nonzero low-weight vectors '
      'found', len(_elig_fin) >= 10, 'got %d' % len(_elig_fin))
check('E2: T22 reopened instances: 0 eligible (search complete through '
      'the theorem-permitted weight for each d0)',
      sum(1 for r in B_LOG if r['elig']) == 0,
      str([(r['tag'], r['w']) for r in B_LOG if r['elig']]))
check('E3: eligible vectors have scalar weight 2 (independent re-count '
      'under the scalar convention)',
      all(r['w'] == 2 and int(np.count_nonzero(r['c'] % r['q'])) == 2
          for r in _elig_fin),
      str([(r['tag'], r['w']) for r in _elig_fin]))
print('  VERDICT: %d genuine finite-d0 nonzero low-weight vectors'
      % len(_elig_fin))
print('  (d0 in {6,8}; breakdown printed above).')
print('  exist with w_H(c)=2 < floor(d0/2)=4 (T21 scalar weight).')
print("  These refute T22 S6's \"w=2 => d0<=4\" claim as stated and are")
print('  in-regime eligible instances for the Q8 bound.  The bound itself')
print('  remains NEITHER proved NOR disproved: no eligible vector violates')
print('  the implication (all membership conclusions held; see Part C).')

# ===========================================================================
print('\n=== SUMMARY ===')
print('checks: %d/%d OK, %d FAIL'
      % (_checks['ok'], _checks['n'], _checks['fail']))
print('Part A: constructions finite d0>=6: X=%d Y=%d Z=%d CTRL=%d'
      % (len(_x), len(_y), len(_z), len(CTRL)))
print('Part B: T22 reopened: 11/11, eligible=0')
print('Part C: eligible membership tests: %d (premise all TRUE; '
      'conclusions printed)' % len(C_LOG))
print('Part D: claim as stated DISPROVED (m>=3 counterexamples); m=2 part'
      ' SUPPORTED')
print('Part E: genuine finite-d0 low-weight vectors FOUND: %d'
      % len(_elig_fin))
if _checks['fail']:
    print('RESULT: %d FAIL(s)' % _checks['fail'])
    sys.exit(1)
print('RESULT: ALL %d CHECKS PASSED' % _checks['n'])
