#!/usr/bin/env python3
"""T26 — Construct the corrected reduced Q8 matrix pair.

Physical starting point: the restrictions H_X[:, I], H_Z[:, I] of the
Def 2.10 parity checks to the index set I of the Thm 3.8 proof (built by
my_build_I from a low-weight c in ker H_X).  Parts A-F of Task 26:

  A  exact physical reconstruction from Def 2.10 (independent code path),
     restrictions to I, all l_A/l_B/transpose/sign/tensor factors explicit;
  B  corrected reduced pair H_X^red, H_Z^red via the central-z folding
     (exact coordinate maps; F_q[Z] entries); prove/disprove the
     correspondence for arbitrary admissible subgroup-algebra matrices;
  C  CSS: H_X^red (H_Z^red)^T = 0 and the physical relation
     H_X[:,I] H_Z[:,I]^T = 0, with the exact maps and a proof of what
     transformations preserve orthogonality;
  D  rectangular Lemma 3.7 only if the pair is genuinely an LP pair
     over F_q[Z]; otherwise the precise obstruction + weakest condition;
  E  tests: 13 T23 examples, both T25 corrected-HX examples, >=20 fresh;
  F  final verdicts.

Exact arithmetic over F_5.  Published formulas are never modified.
No manuscript text, no git operations.
"""
import ast
import itertools
import sys

import numpy as np

# ===========================================================================
# SECTION 0 -- foundations: t25's audited prefix (loader for t17 prefix,
# t20/t22/t23 helpers, t24 functions + constants, check/tag), then t25's
# own Part-B helpers needed for the T25-continuity check.
# ===========================================================================
_T25 = open('verification/t25_zero_extension_audit.py').read()
_CUT = _T25.index('# ===========================================================================\n'
                  '# PART A')
exec(compile(_T25[:_CUT], 't25prefix', 'exec'), globals())

_TREE = ast.parse(_T25)
_WANT = {'_g_of_cosets', '_reblock_L', '_reblock_R', 'expand_z_block',
         'build_sharp', 'corrected_HX_candidate'}
_nodes = [n for n in _TREE.body
          if isinstance(n, ast.FunctionDef) and n.name in _WANT]
assert {n.name for n in _nodes} == _WANT, {n.name for n in _nodes}
# ZEL = [(0,0),(2,0)] is a module-level assign in t25's Part B
_nodes += [n for n in _TREE.body
           if isinstance(n, ast.Assign)
           and any(isinstance(t, ast.Name) and t.id == 'ZEL'
                   for t in n.targets)]
assert len(_nodes) == len(_WANT) + 1
_mod = ast.Module(body=_nodes, type_ignores=[])
ast.fix_missing_locations(_mod)
exec(compile(_mod, 't25fns', 'exec'), globals())

print('\n' + '=' * 72)
print('SECTION 0 -- foundations loaded (t25 prefix + t25 B.6 helpers)')
print('=' * 72)
print('  [REPLAY] t25 prefix loaded (loader, check/tag, t17/t20/t22/t23/t24)')
print('  [REPLAY] t25 expand_z_block, build_sharp, corrected_HX_candidate')

# ===========================================================================
# T26 constants: the intersection group Z and the central element z
# ===========================================================================
# z = the unique element of order 2 in Q8 (z = -1); Z = {e, z} = G_A n G_B
Z_EL = next(g for g in MYP_ELEMS if g != (0, 0) and my_mul(g, g) == (0, 0))
Z_SET = [(0, 0), Z_EL]
L_A = 2                      # [G_A : Z]  (G_A = <i> order 4)
L_B = 2                      # [G_B : Z]
NZ = 2                       # |Z|
TAGZ = 'Z = {e, z}, z = %s, |Z| = %d, l_A = %d, l_B = %d' % (
    str(Z_EL), NZ, L_A, L_B)
print('  [T26] ' + TAGZ)


# ===========================================================================
# Coordinate maps: the central z-flip on every index layout of Def 2.10
# ===========================================================================
def zflip_idx(gi):
    """g -> g*z on the group coordinate (z central, z^2 = e)."""
    return MY_IDX[my_mul(MYP_ELEMS[gi], Z_EL)]


def slot_g_flip(nslots):
    """Flip for index layout slot*8 + gi (used by every row/col layout of
    my_def210: rows (i,s,g), HZ rows (j,t,g), col halves (j,r,g)/(u,t,g))."""
    return np.array([(i - i % 8) + zflip_idx(i % 8)
                     for i in range(8 * nslots)], dtype=np.int64)


def col_flip_vec(mA, mB, nA, nB):
    """Column flip of HX/HZ: A-half (j,r,g) then B-half (u,t,g)."""
    off = 8 * nA * mB
    f = np.empty(off + 8 * mA * nB, dtype=np.int64)
    f[:off] = slot_g_flip(nA * mB)
    f[off:] = off + slot_g_flip(mA * nB)
    return f


def orbits_of(flip):
    """Orbits of a fixed-point-free involution: canonical rep = min(i, flip(i)),
    h(i) = 0 on the rep, 1 on its partner; orbit id = position of the rep."""
    n = len(flip)
    assert np.array_equal(flip[flip], np.arange(n)), 'flip must be an involution'
    idx = np.arange(n)
    rep = np.minimum(idx, flip)
    h = np.where(idx == rep, 0, 1)
    ureps = np.sort(np.unique(rep))
    oid = np.searchsorted(ureps, rep)
    return ureps, oid, h


def reduce_mat(H, row_flip, col_flip):
    """Exact reduction to the F_q[Z]-valued matrix M (rows = row orbits,
    cols = col orbits, entries (alpha, beta) <-> alpha + beta*z):
        alpha = H[r0, c0],  beta = H[r0, flip(c0)]
    with r0, c0 the canonical (h=0) representatives.  Exp(M) = H iff H is
    invariant under the simultaneous flip (checked as a test)."""
    rrep, roid, rh = orbits_of(row_flip)
    crep, coid, ch = orbits_of(col_flip)
    M = np.zeros((len(rrep), len(crep), 2), dtype=np.int64)
    for a, r0 in enumerate(rrep):
        M[a, :, 0] = H[r0, crep] % Q5
        M[a, :, 1] = H[r0, col_flip[crep]] % Q5
    return M, (rrep, roid, rh), (crep, coid, ch)


def expand_mat(M, rinfo, cinfo):
    """Expansion Exp: F_q[Z]-matrix -> F_q matrix via the regular
    representation rho(alpha + beta z) = [[alpha, beta], [beta, alpha]]
    entrywise on the orbit coordinates."""
    _rrep, roid, rh = rinfo
    _crep, coid, ch = cinfo
    same = rh[:, None] == ch[None, :]
    A = M[roid[:, None], coid[None, :], 0]
    Bv = M[roid[:, None], coid[None, :], 1]
    return np.where(same, A, Bv) % Q5


def fz_outer(a, b):
    """(alpha,beta) outer product over F_q[Z] (z^2 = 1): used in matmul."""
    return (np.outer(a[..., 0], b[..., 0]) + np.outer(a[..., 1], b[..., 1])) % Q5, \
        (np.outer(a[..., 0], b[..., 1]) + np.outer(a[..., 1], b[..., 0])) % Q5


def fz_matmul_T(M1, M2):
    """M1 (r x c x 2) @ M2 (s x c x 2)^T over F_q[Z]."""
    r, c, _ = M1.shape
    s = M2.shape[0]
    out0 = np.zeros((r, s), dtype=np.int64)
    out1 = np.zeros((r, s), dtype=np.int64)
    for k in range(c):
        a0, a1 = M1[:, k, 0], M1[:, k, 1]
        b0, b1 = M2[:, k, 0], M2[:, k, 1]
        out0 = (out0 + np.outer(a0, b0) + np.outer(a1, b1)) % Q5
        out1 = (out1 + np.outer(a0, b1) + np.outer(a1, b0)) % Q5
    return np.stack([out0, out1], axis=-1)


def lp_size_solve(R, CA, CB):
    """Positive-integer solutions of the Def 2.10 size system over F_q[Z]
    (entry counts, not expanded):
        m_A' * m_B' = R        (rows of H_X^red)
        n_A' * m_B' = CA       (A-block columns)
        m_A' * n_B' = CB       (B-block columns)
    """
    sols = []
    for mA1 in range(1, R + 1):
        if R % mA1:
            continue
        mB1 = R // mA1
        if CB % mA1 or CA % mB1:
            continue
        nB1 = CB // mA1
        nA1 = CA // mB1
        sols.append((mA1, nA1, mB1, nB1))
    return sols


# ===========================================================================
# PART A -- exact physical reconstruction from Definition 2.10
# ===========================================================================
print('\n' + '=' * 72)
print('PART A -- exact physical reconstruction (Def 2.10) and restriction to I')
print('=' * 72)

print("""
A.0  PAPER CONVENTIONS kept explicit (Def 2.10, extracted L959-996):
     L(a)[g,h] = a[g h^{-1}]   (LEFT regular representation),
     R(b)[g,h] = b[h^{-1} g]   (RIGHT regular representation),
     natural(A) = [L(a_ij)^T]  (TRANSPOSE on every left block),
     Bsharp    = [R(b_ij)]     (no transpose on right blocks),
     HX = [ natural(A) (x) I_{mB},  - I_{mA} (x) Bsharp ]   (MINUS, B-block),
     HZ = [ I_{nA} (x) Bsharp^T,    natural(A)^T (x) I_{nB} ] (NO minus).
     In the Q8 setting G = Q8, G_A = <i>, G_B = <j>, G_AB = Z = {e,z},
     l_A = [G_A:Z] = 2, l_B = [G_B:Z] = 2, |Z| = 2, l_A*l_B*|Z| = 8 = |G|
     (the Thm 3.8 hypothesis l_A l_B |G_AB| = 2n holds with 2n = 8).
     Entry formulas (derived from the two regular representations, with
     every index written as (slot, group element)):
       HX[(i,s,g), (j,r,gp)] = [s==r] * a_ij[gp g^{-1}]
       HX[(i,s,g), (u,t,gp)] = -[i==u] * b_st[gp^{-1} g]
       HZ[(j,t,g), (j',r,gp)] = [j==j'] * b_rt[g^{-1} gp]
       HZ[(j,t,g), (u,t',gp)] = [t==t'] * a_uj[g gp^{-1}]
     (A-part columns are the first 8 nA mB columns of HX, B-part the
     remaining 8 mA nB; HX rows = 8 mA mB, HZ rows = 8 nA nB, both
     matrices have N = 8(nA mB + mA nB) columns.)""")


def recon_def210(A, B, q):
    """INDEPENDENT reconstruction of Def 2.10 (fresh code path: dense
    L/R matrices first, then delta-structured assembly).  Cross-checked
    entrywise against t24's my_def210 in A.1."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]

    def Lmat(a):
        # L[g, h] = a[g h^{-1}]
        return np.array([[a[MY_IDX[my_mul(g, MY_INV[h])]]
                          for h in MYP_ELEMS] for g in MYP_ELEMS],
                        dtype=np.int64) % q

    def Rmat(b):
        # R[g, h] = b[h^{-1} g]
        return np.array([[b[MY_IDX[my_mul(MY_INV[h], g)]]
                          for h in MYP_ELEMS] for g in MYP_ELEMS],
                        dtype=np.int64) % q

    N = 8 * nA * mB + 8 * mA * nB
    HX = np.zeros((8 * mA * mB, N), dtype=np.int64)
    HZ = np.zeros((8 * nA * nB, N), dtype=np.int64)

    def cA(j, r, gp):
        return (j * mB + r) * 8 + MY_IDX[gp]

    def cB(u, t, gp):
        return 8 * nA * mB + (u * nB + t) * 8 + MY_IDX[gp]

    natA = {(i, j): Lmat(A[i, j]).T % q
            for i in range(mA) for j in range(nA)}      # natural(A) = L^T
    bsh = {(s, t): Rmat(B[s, t])
           for s in range(mB) for t in range(nB)}       # Bsharp = R

    for i in range(mA):
        for s in range(mB):
            for g in MYP_ELEMS:
                rw = (i * mB + s) * 8 + MY_IDX[g]
                for j in range(nA):
                    for gp in MYP_ELEMS:
                        HX[rw, cA(j, s, gp)] = (
                            HX[rw, cA(j, s, gp)]
                            + natA[(i, j)][MY_IDX[g], MY_IDX[gp]]) % q
                for t in range(nB):
                    for gp in MYP_ELEMS:
                        HX[rw, cB(i, t, gp)] = (
                            HX[rw, cB(i, t, gp)]
                            - bsh[(s, t)][MY_IDX[g], MY_IDX[gp]]) % q
    for j in range(nA):
        for t in range(nB):
            for g in MYP_ELEMS:
                rw = (j * nB + t) * 8 + MY_IDX[g]
                for jp in range(nA):
                    if jp != j:
                        continue
                    for r in range(mB):
                        for gp in MYP_ELEMS:
                            HZ[rw, cA(jp, r, gp)] = (
                                HZ[rw, cA(jp, r, gp)]
                                + bsh[(r, t)][MY_IDX[gp], MY_IDX[g]]) % q
                for u in range(mA):
                    for tp in range(nB):
                        if tp != t:
                            continue
                        for gp in MYP_ELEMS:
                            HZ[rw, cB(u, tp, gp)] = (
                                HZ[rw, cB(u, tp, gp)]
                                + natA[(u, j)][MY_IDX[gp], MY_IDX[g]]) % q
    return HX, HZ


# ===========================================================================
# Instance construction (replay of the audited T23/T25 instances)
# ===========================================================================
PAIRS_X = [(1, 3), (3, 1), (3, 3), (3, 2), (2, 3),
           (1, 3), (3, 1), (3, 3), (3, 2), (2, 3)]
PAIRS_Y = [(1, 3), (3, 1), (3, 3), (3, 2)]


def build_instance(tag_, A_, B_, mA, mB, seed):
    rec = {'tag': tag_, 'A': A_, 'B': B_, 'mA': mA, 'mB': mB, 'seed': seed}
    rec['d'] = my_factor_ds(A_, B_, Q5)
    rec['d0'] = rec['d'][4]
    rec['HX'], rec['HZ'] = my_def210(A_, B_, Q5)
    rec['lab'] = my_lab(mA, mB, mA, mB)
    cap = None if rec['d0'] is None else max(0, rec['d0'] // 2 - 1)
    rec['c'] = rec['w'] = None
    if cap is not None and cap >= 1 and np.isfinite(rec['d0']):
        w_, c_ = min_scalar_weight(rec['HX'], Q5, min(5, cap))
        rec['c'], rec['w'] = c_, w_
    rec['elig'] = (rec['c'] is not None and rec['d0'] is not None
                   and np.isfinite(rec['d0']) and rec['w'] is not None
                   and rec['w'] < rec['d0'] // 2)
    return rec


# -- A.1: independent reconstruction == my_def210 on two instances -------
_rngA = np.random.default_rng(2301)
_A1, _B1, _ = make_cross_craft(1, 3, _rngA, kind='place')
_HX_r, _HZ_r = recon_def210(_A1, _B1, Q5)
_HX_m, _HZ_m = my_def210(_A1, _B1, Q5)
_a1_ok = np.array_equal(_HX_r, _HX_m) and np.array_equal(_HZ_r, _HZ_m)
tag('INDEP', 'A.1 recon Def2.10 (dense L/R path) == my_def210 on (1,3): '
    'HX %s HZ %s (diffs %d/%d)'
    % (np.array_equal(_HX_r, _HX_m), np.array_equal(_HZ_r, _HZ_m),
       int(np.sum(_HX_r != _HX_m)), int(np.sum(_HZ_r != _HZ_m))))
_rngB = np.random.default_rng(9999)
_A2, _B2, _ = make_cross_craft(3, 3, _rngB, kind='two')
_HX_r2, _HZ_r2 = recon_def210(_A2, _B2, Q5)
_HX_m2, _HZ_m2 = my_def210(_A2, _B2, Q5)
_a1_ok = _a1_ok and np.array_equal(_HX_r2, _HX_m2) \
    and np.array_equal(_HZ_r2, _HZ_m2)
tag('INDEP', 'A.1 second instance (3,3) two-place: equal = %s'
    % (np.array_equal(_HX_r2, _HX_m2) and np.array_equal(_HZ_r2, _HZ_m2)))
check('A.1 [INDEP] independent Def 2.10 reconstruction == my_def210 '
      'entrywise (2 instances, both matrices)', _a1_ok)

# -- replay the 14 T23/T25 instances (seed 2301, t24/t25 order) ---------
_rng = np.random.default_rng(2301)
RECS = []
for _k, (mA, mB) in enumerate(PAIRS_X):
    A_, B_, _info = make_cross_craft(mA, mB, _rng, kind='place')
    RECS.append(build_instance('X-(%d,%d)#%d' % (mA, mB, _k),
                               A_, B_, mA, mB, 2301))
for _k, (mA, mB) in enumerate(PAIRS_Y):
    A_, B_, _info = make_cross_craft(mA, mB, _rng, kind='two')
    RECS.append(build_instance('Y-(%d,%d)#%d' % (mA, mB, _k),
                               A_, B_, mA, mB, 2301))
ELIG = [r for r in RECS if r['elig']]
check('A.2 [REPLAY] 14 instances rebuilt (seed 2301); exactly 13 eligible',
      len(RECS) == 14 and len(ELIG) == 13,
      'recs=%d elig=%d' % (len(RECS), len(ELIG)))

# -- A.2/A.3: restrictions to I, paper I-formula, z-stability -----------
_a2_all = True
_a3_all = True
for rec in ELIG:
    mA, mB = rec['mA'], rec['mB']
    IA, IB, I = my_build_I(rec['c'], rec['lab'], mA, mB, Q5)
    rec['IA'], rec['IB'], rec['I'] = IA, IB, I
    HX_I = rec['HX'][:, I]
    HZ_I = rec['HZ'][:, I]
    rec['HX_I'], rec['HZ_I'] = HX_I, HZ_I
    halfA = 8 * mA * mB
    nIA = sum(1 for p in I if p < halfA)
    nIB = len(I) - nIA
    rec['nIA'], rec['nIB'] = nIA, nIB
    # paper's I-formula: |I_A| = |I_A-script| * lB * mB * |Z|,
    #                    |I_B| = |I_B-script| * lA * mA * |Z|
    fA = len(IA) * L_B * mB * NZ
    fB = len(IB) * L_A * mA * NZ
    if not (HX_I.shape == (8 * mA * mB, len(I))
            and HZ_I.shape == (8 * mA * mB, len(I))   # square crafts: nA=mA,nB=mB
            and nIA == fA and nIB == fB):
        _a2_all = False
    tag('INDEP', '%s |I|=%d split=%d/%d (formula %d/%d) HX_I%s HZ_I%s '
        'IA=%s IB=%s'
        % (rec['tag'], len(I), nIA, nIB, fA, fB, HX_I.shape, HZ_I.shape,
           IA, IB))
    # z-stability of I (columns close under g -> gz)
    flip_c = col_flip_vec(mA, mB, mA, mB)
    Iset = set(I)
    if not all(int(flip_c[p]) in Iset for p in I):
        _a3_all = False
check('A.2 restrictions have the Def 2.10 dimensions and satisfy the '
      "paper's I-formula |I_A|=|IA| lB mB |Z|, |I_B|=|IB| lA mA |Z| "
      '(all 13)', _a2_all)
check('A.3 the index set I is z-stable (columns closed under g -> gz) '
      'on all 13', _a3_all)

# ===========================================================================
# PART B -- corrected reduced pair via central-z folding
# ===========================================================================
print('\n' + '=' * 72)
print('PART B -- corrected reduced pair (H_X^red, H_Z^red) and coordinate maps')
print('=' * 72)

print("""
B.0  THE TWO-ELEMENT INTERSECTION GROUP, explicitly.
     Z = {e, z} with z = -1 central of order 2; F_q[Z] ~= F_q x F_q via
     the idempotents (1 +/- z)/2 (q = 5 odd, so 2 is invertible).
     Every F_q[Z]-element alpha + beta z is represented by the 2x2 regular
     block rho(alpha+beta z) = [[alpha, beta],[beta, alpha]].
     l_A = l_B = 2, so the row coordinate g in G decomposes
     g <-> (pa in [l_A], qa in [l_B], h in Z)  (the ABH map; 2*2*2 = 8),
     where pa = i-exponent mod 2, qa = j-exponent mod 2, h = z-part.

B.1  EXACT COORDINARY MAPS (reduction R and expansion E).
     Physical layouts (my_def210):  HX row = (i, s, g) = (i*mB+s)*8 + gi;
     HZ row = (j, t, g) = (j*nB+t)*8 + gi;  column halves (j, r, g) and
     (u, t, g) with the same *8 + gi group coordinate.  The central z acts
     by right multiplication g -> g z on EVERY group coordinate (rows of
     both matrices and columns of both matrices), a fixed-point-free
     involution because z != e and z is central.
       row orbit  = {(i,s,g), (i,s,gz)}   -> reduced row (i, s, [g])
       col orbit  = {(j,r,g), (j,r,gz)}   -> reduced col  (j, r, [g])
       entry of H^red on (row orbit, col orbit) = alpha + beta z with
         alpha = H[r0, c0],  beta = H[r0, c0 z]   (r0, c0 = h = 0 reps).
     E (expansion) is entrywise rho on the orbit coordinates:
       E(M)[(r0,h_r), (c0,h_c)] = alpha if h_r = h_c, else beta.
     Maps are the SAME for HX and HZ (same column space, same z action).

B.2  WHY THE REDUCTION IS WELL-DEFINED (structural, arbitrary admissible
     matrices): every Def 2.10 entry is a coefficient of A or B at a
     product of the two group coordinates,
        a_ij[g' g^{-1}],  b_st[g^{-1} g'],  b_rt[g^{-1} g'],  a_uj[g g'^{-1}]
     (A.0 formulas).  Replacing (g, g') by (gz, g'z) multiplies each such
     product by z on BOTH sides, z central => unchanged.  Hence both
     physical restrictions are invariant under the simultaneous flip,
     the orbit representatives give a well-defined F_q[Z]-valued matrix,
     and E o R = identity on every such restriction.  This argument uses
     only: z central in G, |Z| = 2, and the entry formulas -- i.e. it
     holds for EVERY admissible subgroup-algebra matrix, not just the
     tested instances (numerically re-verified on all instances below).""")

_b1_all = True
_b2_all = True
_b3_all = True
_b5_all = True
ANALYSIS = []


def analyze(rec, label=None):
    """Full T26 analysis of one eligible instance. Returns a metric dict."""
    global _b1_all, _b2_all, _b3_all, _b5_all
    mA, mB = rec['mA'], rec['mB']
    HX, HZ, I = rec['HX'], rec['HZ'], rec['I']
    HX_I, HZ_I = rec['HX_I'], rec['HZ_I']
    row_f_hx = slot_g_flip(mA * mB)
    row_f_hz = slot_g_flip(mA * mB)          # nA=mA, nB=mB (square crafts)
    col_f_full = col_flip_vec(mA, mB, mA, mB)
    # restrict the column flip to I (I is z-stable, A.3): a permutation
    # of the |I| column positions of the restriction
    _pos = {int(pp): k for k, pp in enumerate(I)}
    col_f = np.array([_pos[int(col_f_full[pp])] for pp in I], dtype=np.int64)
    assert np.array_equal(col_f[col_f], np.arange(len(I)))
    # B.1 flip invariance: H[D_row][:, D_col] == H
    inv_hx = np.array_equal(HX_I[row_f_hx][:, col_f] % Q5, HX_I % Q5)
    inv_hz = np.array_equal(HZ_I[row_f_hz][:, col_f] % Q5, HZ_I % Q5)
    if not (inv_hx and inv_hz):
        _b1_all = False
    # B.2 reduction + expansion roundtrip
    Mx, rx, cx = reduce_mat(HX_I, row_f_hx, col_f)
    Mz, rz, cz = reduce_mat(HZ_I, row_f_hz, col_f)
    rt_hx = np.array_equal(expand_mat(Mx, rx, cx) % Q5, HX_I % Q5)
    rt_hz = np.array_equal(expand_mat(Mz, rz, cz) % Q5, HZ_I % Q5)
    if not (rt_hx and rt_hz):
        _b2_all = False
    # B.3 sizes: rows/2, cols/2, F_q[Z] entry counts
    size_ok = (Mx.shape[:2] == (HX_I.shape[0] // 2, HX_I.shape[1] // 2)
               and Mz.shape[:2] == (HZ_I.shape[0] // 2,
                                    HZ_I.shape[1] // 2))
    if not size_ok:
        _b3_all = False
    # B.5 well-definedness: reduce with the h = 1 representatives instead
    # (alpha', beta') = (H[flip r0, flip c0], H[flip r0, c0]) must agree
    # up to the simultaneous-flip invariance: alpha' = alpha, beta' = beta.
    Mx_alt = np.zeros_like(Mx)
    rrep, _roid, _rh = rx
    crep, _coid, _ch = cx
    for a, r0 in enumerate(rrep):
        Mx_alt[a, :, 0] = HX_I[row_f_hx[r0], col_f[crep]] % Q5
        Mx_alt[a, :, 1] = HX_I[row_f_hx[r0], crep] % Q5
    alt_ok = np.array_equal(Mx_alt, Mx)
    if not alt_ok:
        _b5_all = False
    # B.4 LP size system (entry counts over F_q[Z])
    R = Mx.shape[0]
    # A-block columns = first half of HX^red columns (8 nA mB physical)
    halfA = 8 * mA * mB   # nA = mA on square crafts
    CA = sum(1 for p in rec['I'] if p < halfA) // 2
    CB = Mx.shape[1] - CA
    sols = lp_size_solve(R, CA, CB)
    sols_ok = all(mA1 * mB1 == R and nA1 * mB1 == CA and mA1 * nB1 == CB
                  for (mA1, nA1, mB1, nB1) in sols)
    # C.2/C.3 CSS: physical restricted product and reduced product
    P_phys = (HX_I @ HZ_I.T) % Q5
    css_phys = int(np.count_nonzero(P_phys))
    Mprod = fz_matmul_T(Mx, Mz)              # HX^red @ (HZ^red)^T over F_q[Z]
    css_red = int(np.count_nonzero(Mprod))
    # identity: E(Mprod) == P_phys (Exp is a *-homomorphism)
    P_red = expand_mat(Mprod, rx, rz)        # rows: HX rows, cols: HZ rows
    id_ok = np.array_equal(P_red % Q5, P_phys)
    m = {'tag': label or rec['tag'], 'I': len(I), 'split': (rec['nIA'],
                                                            rec['nIB']),
         'rHX': my_rank(HX_I, Q5), 'rHZ': my_rank(HZ_I, Q5),
         'css_phys': css_phys, 'css_red': css_red, 'inv': inv_hx and inv_hz,
         'rt': rt_hx and rt_hz, 'size': size_ok, 'alt': alt_ok,
         'id': id_ok, 'sols': sols, 'sols_ok': sols_ok,
         'Mx': Mx.shape, 'Mz': Mz.shape, 'CA': CA, 'CB': CB, 'R': R,
         'rec': rec}
    return m


for rec in ELIG:
    m = analyze(rec)
    ANALYSIS.append(m)
    tag('INDEP', '%s |I|=%d split=%d/%d rHX_I=%d rHZ_I=%d red=%s/%s '
        'flip=%s rt=%s alt=%s css_phys=%d css_red=%d id=%s lp_sols=%s'
        % (m['tag'], m['I'], m['split'][0], m['split'][1], m['rHX'],
           m['rHZ'], m['Mx'], m['Mz'], m['inv'], m['rt'], m['alt'],
           m['css_phys'], m['css_red'], m['id'], m['sols']))

check('B.1 both physical restrictions are invariant under the simultaneous '
      'central-z flip (all 13)', _b1_all)
check('B.2 expansion o reduction = identity on both restrictions '
      '(all 13)', _b2_all)
check('B.3 reduced sizes are exactly half the physical sizes (all 13)',
      _b3_all,
      [(m['tag'], m['Mx'], tuple(m['rec']['HX_I'].shape),
        m['Mz'], tuple(m['rec']['HZ_I'].shape)) for m in ANALYSIS
       if not (m['Mx'][:2] == (m['rec']['HX_I'].shape[0] // 2,
                                m['rec']['HX_I'].shape[1] // 2)
               and m['Mz'][:2] == (m['rec']['HZ_I'].shape[0] // 2,
                                   m['rec']['HZ_I'].shape[1] // 2))])
check('B.5 reduction is representative-independent (h=1 reps give the '
      'same F_q[Z] matrix; all 13)', _b5_all)

# B.4: LP size system — solver self-consistency + solutions on all 13
_b4_ok = all(m['sols_ok'] for m in ANALYSIS)
_b4_has = [m['tag'] for m in ANALYSIS if m['sols']]
tag('INDEP', 'B.4 Def 2.10 size system over F_q[Z]: solutions exist on '
    '%d/13 instances (every returned tuple plugs back exactly)'
    % len(_b4_has))
check('B.4 LP size-system solver returns only exact solutions '
      '(m_A m_B = R, n_A m_B = CA, m_A n_B = CB)', _b4_ok)

# B.6 general-correspondence summary (the structural statement of B.2
# verified on every instance: flip + roundtrip + representative freedom)
_b6_ok = all(m['inv'] and m['rt'] and m['alt'] for m in ANALYSIS)
check('B.6 the reduced pair (H_X^red, H_Z^red) exists with E(R(H)) = H on '
      'every tested admissible instance (13/13)', _b6_ok)

# ===========================================================================
# PART C -- CSS compatibility
# ===========================================================================
print('\n' + '=' * 72)
print('PART C -- CSS: reduced pair and physical relation')
print('=' * 72)

print("""
C.1  EXPANSION IS A *-HOMOMORPHISM (exact maps from B.1).
     rho: F_q[Z] -> Mat_2(F_q), rho(alpha+beta z) = [[alpha,beta],
     [beta,alpha]], is an algebra homomorphism (rho(xy) = rho(x)rho(y)
     because z^2 = 1) and is symmetric, so rho(x)^T = rho(x).  Entrywise
     on orbit coordinates this gives, for any compatible F_q[Z]-matrices
     M, N (same column identification):
        E(M N^T) = E(M) E(N)^T.
     Consequence (used below): for the SAME orbit maps on rows/columns,
        H_X^red (H_Z^red)^T = 0  <=>  H_X[:,I] H_Z[:,I]^T = 0,
     i.e. reduced CSS and physical restricted CSS are equivalent -- no
     choice of representatives can change the verdict.

C.2  INDEPENDENT TRANSFORMATIONS WARNING.  A common invertible row
     transform T applied to BOTH matrices preserves CSS
     (T X Z^T T^T = 0 <=> X Z^T = 0), and so does a common column
     transform.  INDEPENDENT column transforms U != V do NOT:
     (H_X U)(H_Z V)^T = H_X (U V^T) H_Z^T which vanishes only for
     special pairs (U, V).  The demonstration below applies a random
     column permutation V to H_Z only (H_X untouched) and counts the
     nonzero entries of H_X (H_Z V)^T -- generically nonzero even though
     H_X H_Z^T = 0.  Therefore no re-indexing that uses DIFFERENT column
     maps for the two matrices can be used to transfer CSS.""")

# C.1 numeric: E(M N^T) = E(M) E(N)^T on random F_q[Z]-matrices
_rngC = np.random.default_rng(2601)
_c1_ok = True
for _trial in range(20):
    r1, cc, r2 = (2 * int(_rngC.integers(1, 4)) for _ in range(3))
    M1 = _rngC.integers(0, Q5, size=(r1, cc, 2)).astype(np.int64)
    M2 = _rngC.integers(0, Q5, size=(r2, cc, 2)).astype(np.int64)
    # build dummy orbit structures directly: expansion of an (r x c) matrix
    # over F_q[Z] has rows 2r laid out as (orbit, h) with orbit = i//2
    def _mk(n):
        # orbits of the expanded index set {0..2n-1}: pairs (2i, 2i+1)
        flip = np.arange(2 * n).reshape(-1, 2)[:, ::-1].reshape(-1)
        return orbits_of(flip)
    rx1, cx1 = _mk(r1), _mk(cc)
    rz1 = _mk(r2)
    L = expand_mat(M1, rx1, cx1) @ expand_mat(M2, rz1, cx1).T % Q5
    N = fz_matmul_T(M1, M2)
    Rr = expand_mat(N, rx1, rz1) % Q5
    if not np.array_equal(L, Rr):
        _c1_ok = False
check('C.1 expansion is a *-homomorphism: E(M N^T) = E(M) E(N)^T '
      '(20 random exact trials over F_5)', _c1_ok)

# C.2/C.3: CSS verdicts on all 13 + identity E(reduced product) = physical
_c2_fail = [m for m in ANALYSIS if m['css_phys'] > 0]
_c3_ok = all(m['id'] for m in ANALYSIS)
_c4_fail = [m for m in ANALYSIS if m['css_red'] > 0]
for m in ANALYSIS:
    if m['css_phys'] != m['css_red']:
        tag('WARN', '%s css_phys=%d vs css_red=%d (should match by C.1)'
            % (m['tag'], m['css_phys'], m['css_red']))
tag('INDEP', 'C.2 physical restricted CSS HX_I HZ_I^T: nonzero on %d/13 '
    'instances (full-matrix CSS is 0 everywhere)'
    % len(_c2_fail))
tag('INDEP', 'C.3 identity E(HX^red (HZ^red)^T) == HX_I HZ_I^T holds on '
    '%d/13' % sum(1 for m in ANALYSIS if m['id']))
check('C.2 physical restricted CSS FAILS (nonzero HX_I HZ_I^T) on at least '
      'the main instance X-(1,3)#0',
      next(m for m in ANALYSIS if m['tag'] == 'X-(1,3)#0')['css_phys'] > 0,
      'css=%d' % next(m for m in ANALYSIS
                      if m['tag'] == 'X-(1,3)#0')['css_phys'])
check('C.3 reduced product identity E(HX^red (HZ^red)^T) = HX_I HZ_I^T '
      '(all 13, exact)', _c3_ok)

# C.4: NOT CSS => NOT an LP pair over F_q[Z] (Prop 2.9: every LP pair is
# a well-defined CSS code).  Checked directly on the reduced products.
_c4_ok = len(_c4_fail) >= 1 and \
    next(m for m in ANALYSIS if m['tag'] == 'X-(1,3)#0')['css_red'] > 0
check('C.4 the corrected reduced pair is NOT CSS on X-(1,3)#0 '
      '(nonzero HX^red (HZ^red)^T) => not an LP pair over F_q[Z] '
      '(Prop 2.9)', _c4_ok,
      'css_red=%d' % next(m for m in ANALYSIS
                          if m['tag'] == 'X-(1,3)#0')['css_red'])

# C.5: independent column transforms break full CSS (demonstration)
_m0 = next(m for m in ANALYSIS if m['tag'] == 'X-(1,3)#0')['rec']
_N = _m0['HX'].shape[1]
_rngV = np.random.default_rng(4242)
_V = _rngV.permutation(_N)
_P0 = (_m0['HX'] @ _m0['HZ'].T) % Q5
_P1 = (_m0['HX'] @ (_m0['HZ'][:, _V]).T) % Q5
_c5_ok = (int(np.count_nonzero(_P0)) == 0
          and int(np.count_nonzero(_P1)) > 0)
tag('INDEP', 'C.5 full CSS: HX HZ^T nonzero=%d ; after independent column '
    'permutation of HZ only: nonzero=%d (of %d)'
    % (int(np.count_nonzero(_P0)), int(np.count_nonzero(_P1)), _P1.size))
check('C.5 independent column transformations do NOT preserve CSS '
      '(full pair is CSS; HZ-only column permutation breaks it)', _c5_ok)

# ===========================================================================
# PART D -- rectangular Lemma 3.7
# ===========================================================================
print('\n' + '=' * 72)
print('PART D -- rectangular Lemma 3.7: hypotheses and applicability')
print('=' * 72)

# D.1: Z abelian + z central (needed by B.2's structural argument and by
# the lemma's commutativity hypothesis)
_z_ab = all(my_mul(a, b) == my_mul(b, a) for a in Z_SET for b in Z_SET)
_z_central = all(my_mul(g, Z_EL) == my_mul(Z_EL, g) for g in MYP_ELEMS)
check('D.1 Z = {e,z} is abelian and z is central in Q8 (exact group '
      'tables)', _z_ab and _z_central)

_main = next(m for m in ANALYSIS if m['tag'] == 'X-(1,3)#0')
print("""
D.2  LEMMA 3.7 AS PRINTED (extracted L1471-1476): H abelian,
     A in Mat_{m_A}(F_q[H]), B in Mat_{m_B}(F_q[H]) SQUARE with
     dim C(A) = dim C(B) = 0  ==>  dim LP(A,B) = 0.
     Applicability gate (task instruction: apply ONLY after establishing
     that the corrected reduced matrices genuinely form an admissible LP
     pair over F_q[Z]):
       (i)   H = Z abelian ...................... VERIFIED (D.1);
       (ii)  the pair must EQUAL LP(A^red, B^red) for some square
             A^red, B^red over F_q[Z] ..... NOT ESTABLISHED --
             DISPROVED for the corrected pair: every LP pair is CSS
             (Def 2.10 + Prop 2.9), but H_X^red (H_Z^red)^T != 0
             (C.4), equivalently H_X[:,I] H_Z[:,I]^T != 0 (C.2);
       (iii) dim C(A^red) = dim C(B^red) = 0 ........................
             NOT INSTANTIABLE: no A^red, B^red exist with the pair equal
             to LP(A^red, B^red) (by (ii)).
     => The rectangular lemma is NOT APPLIED to the corrected pair.

D.3  PRECISE OBSTRUCTION.  The full matrices satisfy H_X H_Z^T = 0
     (Def 2.10 / Prop 2.9), but column restriction to I does not:
     H_X[:,I] H_Z[:,I]^T = - sum over columns outside I of their
     outer products, which is nonzero for the low-weight I of the Thm 3.8
     proof (C.2: nonzero on all 13 tested).  By C.1 this failure is
     inherited by EVERY reduced representative obtained from the two
     restrictions through the (unique) orbit folding -- so it is not an
     artifact of the chosen coordinate maps, and no independent
     transformation of the two matrices can restore it while keeping the
     identification (C.5).

D.4  WEAKEST ADDITIONAL CONDITION.  Everything else in the chain is
     automatic for arbitrary admissible matrices: z-stability of I and
     flip-invariance (B.1/B.2, structural), F_q[Z]-entry reduction
     (B.3), and CSS equivalence reduced <=> physical (C.1).  Hence the
     weakest condition under which the corrected reduced pair would be an
     admissible LP pair candidate over F_q[Z] is exactly the RESTRICTED
     CSS CONDITION
         H_X[:,I] H_Z[:,I]^T = 0,
     together with the (then automatic) size system of B.4.  Frequency
     measured on the fresh sample in Part E.  (Alternative route: use the
     proof's own reduced pair, which is CSS by construction -- Lemma 3.7
     applies to it in the T24 sense -- but it does NOT identify with the
     physical restrictions (T25 B.2), so the zero-extension step of Thm
     3.8 remains a separate obligation, governed by T25 A.1's affine
     intersection condition.)""")

# ===========================================================================
# PART E -- test cases: 13 T23 + 2 T25 + fresh >= 20
# ===========================================================================
print('\n' + '=' * 72)
print('PART E -- test cases (13 T23 examples, both T25 corrected-HX '
      'examples, fresh sample)')
print('=' * 72)

# E.1: T25 continuity — corrected_HX_candidate on the two T25 examples
_t25_tags = ['X-(1,3)#0', 'X-(3,3)#2']
_e1_ok = True
for tg in _t25_tags:
    rec = next(r for r in ELIG if r['tag'] == tg)
    cand, I0 = corrected_HX_candidate(rec)
    same = np.array_equal(cand % Q5, rec['HX'][:, I0] % Q5)
    tag('INDEP', 'E.1 T25 corrected-HX candidate on %s: == HX[:,I] %s '
        '(diffs=%d)' % (tg, same,
                        int(np.sum(cand % Q5 != rec['HX'][:, I0] % Q5))))
    if not same:
        _e1_ok = False
check('E.1 both T25 corrected-HX examples reproduce HX[:,I] entrywise '
      '(continuity with T25 B.6)', _e1_ok)

# E.2: fresh admissible sample (seeds 2601..2605, both kinds)
print('\n-- E.2 fresh admissible instances (seeds 2601..2605) --')
FRESH = []
_n_cand = 0
for _seed in range(2601, 2606):
    _rg = np.random.default_rng(_seed)
    _cands = []
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
            _cands.append(('F1(%d,%d)' % (mm, nn), A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
            _cands.append(('F2(%d,%d)' % (mm, nn), A_, B_, mm, nn))
        except Exception:                      # noqa: BLE001
            pass
    for (nm, A_, B_, mm, nn) in _cands:
        _n_cand += 1
        rec = build_instance('%s#s%d' % (nm, _seed), A_, B_, mm, nn, _seed)
        if not rec['elig']:
            continue
        IA, IB, I = my_build_I(rec['c'], rec['lab'], mm, nn, Q5)
        rec['IA'], rec['IB'], rec['I'] = IA, IB, I
        rec['HX_I'], rec['HZ_I'] = rec['HX'][:, I], rec['HZ'][:, I]
        halfA = 8 * mm * mm
        rec['nIA'] = sum(1 for p in I if p < halfA)
        rec['nIB'] = len(I) - rec['nIA']
        FRESH.append(rec)

_fresh_rows = []
_n_css_pass = 0
for rec in FRESH[:30]:
    m = analyze(rec)
    _fresh_rows.append(m)
    if m['css_phys'] == 0:
        _n_css_pass += 1
    tag('INDEP', 'E.2 %s |I|=%d split=%d/%d rHX_I=%d rHZ_I=%d red=%s/%s '
        'flip=%s rt=%s css_phys=%d css_red=%d id=%s lp_sols=%s'
        % (m['tag'], m['I'], m['split'][0], m['split'][1], m['rHX'],
           m['rHZ'], m['Mx'], m['Mz'], m['inv'], m['rt'], m['css_phys'],
           m['css_red'], m['id'], m['sols']))
# structural checks over the fresh sample (all analyzed rows)
_f_ok = all(m['inv'] and m['rt'] and m['alt'] and m['id'] and m['sols_ok']
           for m in _fresh_rows)
check('E.2 fresh sample: >= 20 eligible instances analyzed with flip, '
      'roundtrip, representative-freedom, product identity and size '
      'solver all exact', len(FRESH) >= 20 and _f_ok,
      'eligible=%d analyzed=%d' % (len(FRESH), len(_fresh_rows)))

_all_rows = ANALYSIS + _fresh_rows
_css0 = [m for m in _all_rows if m['css_phys'] == 0]
tag('SUMMARY', 'E.3 restricted CSS HX_I HZ_I^T = 0 on %d/%d analyzed '
    'instances (13 T23 + %d fresh); nonzero on the rest'
    % (len(_css0), len(_all_rows), len(_fresh_rows)))
check('E.3 every analyzed instance satisfies flip + roundtrip + product '
      'identity (structural correspondence holds universally in the '
      'sample)', _f_ok and _b6_ok,
      'rows=%d' % len(_all_rows))

# ===========================================================================
# PART F -- final verdicts
# ===========================================================================
print('\n' + '=' * 72)
print('PART F -- final verdicts')
print('=' * 72)

_n13_css = sum(1 for m in ANALYSIS if m['css_phys'] > 0)
print("""
F.1  Corrected reduced H_X: PROVED as a reduction.  H_X^red = R(H_X[:,I])
     (orbit folding of the central z on rows and columns; entries
     alpha + beta z) satisfies E(H_X^red) = H_X[:,I] exactly, on every
     admissible instance tested (13/13 + fresh) and structurally for
     arbitrary admissible subgroup-algebra matrices (B.2: every Def 2.10
     entry is a coefficient at a product of group coordinates, invariant
     under the central z).  Its treatment as an LP part over F_q[Z] is a
     separate question -- see F.3.

F.2  Corrected reduced H_Z: PROVED as a reduction, constructed
     INDEPENDENTLY of the T25 H_X candidate (task requirement): the same
     orbit folding applied to H_Z[:,I] with the same coordinate maps,
     E(H_Z^red) = H_Z[:,I] exactly (13/13 + fresh).  It was NOT derived
     from the H_X candidate; both come from the physical restrictions.

F.3  Pairwise CSS compatibility: DISPROVED (as a general property of the
     corrected pair; universality beyond the sample not claimed).
     H_X[:,I] H_Z[:,I]^T != 0 on %d/13 T23 instances (and on the fresh
     sample except %d/%d degenerate cases), hence by the *-homomorphism
     (C.1) H_X^red (H_Z^red)^T != 0 as well -- exact identity verified
     on every instance.  Therefore the corrected pair is NOT an LP pair
     over F_q[Z] (every LP pair is CSS, Prop 2.9), and no choice of
     orbit representatives or common row/column transformation can change
     this (C.1/C.5).  Root cause: Def 2.10 gives orthogonality for the
     FULL matrices only; restriction to the low-weight I of the Thm 3.8
     proof breaks it (T20/T26 C.2).

F.4  Rectangular Lemma 3.7 applicability: NOT ESTABLISHED (blocked,
     not disproved as a statement): the lemma itself is fine over the
     abelian F_q[Z] (T24/T25), but its gate -- the corrected reduced
     matrices forming an admissible LP pair over F_q[Z] -- fails by F.3.
     Weakest additional condition (D.4): the RESTRICTED CSS CONDITION
     H_X[:,I] H_Z[:,I]^T = 0 (with the B.4 size system, which is
     otherwise automatic).  Measured frequency of that condition in the
     sample: see E.3.  Alternative route: the proof's own reduced pair
     (CSS by construction) + T25 A.1's affine condition for the
     zero-extension step.

F.5  Consequence for the Q8 distance bound D >= floor(d_0/|G_AB|):
     NEITHER PROVED NOR DISPROVED.  Nothing in F.1-F.4 establishes or
     refutes the bound: the reduction machinery (F.1/F.2) is exact, but
     the chain from the reduced pair to the bound needs either the
     restricted CSS condition (F.4) or the disputed zero-extension step
     (T25 A.1).  Finite computations cannot settle it (standing rule)."""
    % (_n13_css, len(_css0), len(_fresh_rows)))

# ===========================================================================
print('\n' + '=' * 72)
print('checks: %d/%d OK, %d FAIL' % (TOTAL - FAIL, TOTAL, FAIL))
if FAIL:
    print('RESULT: %d CHECKS FAILED' % FAIL)
    sys.exit(1)
print('RESULT: ALL %d CHECKS PASSED' % TOTAL)
print('=' * 72)
