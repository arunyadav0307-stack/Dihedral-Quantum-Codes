#!/usr/bin/env python3
"""T25 — Physical-to-Reduced Identification and Zero-Extension Proof Audit.

Exact finite-field arithmetic (q = 5) throughout.  No manuscript text.
No GitHub commits.  The Q8 bound D >= floor(d0/2) is NEVER claimed proved
or disproved without a complete argument.

PART A  zero-extension implication: exact iff condition, coefficient form,
        audit of T24's 'stmt2 => stmt3' claim, small exact counterexample.
PART B  physical H_Z[:,I] vs the PRINTED reduced H_Z[I] of Thm 3.8:
        exact coordinate/row/column maps, row-space relation, inventory of
        missing transpose/sign/tensor/l_A,l_B factors (published formula
        never silently modified — it is evaluated literally).
PART C  rectangular Lemma 3.7: independent proof (Kunneth), assumptions,
        coefficient algebra F_q[Z] vs F_q[Q8], semisimplicity vs
        commutativity, hypotheses of the physical partial matrices.
PART D  all 13 verified examples: ranks, restricted coefficients, full
        row combination, outside-I leakage, adjusted coefficients.
PART E  structural identification analysis + genuine counterexample
        search (c in ker HX, scalar w < floor(d0/2), membership conclusion).
PART F  final verdicts (six items).

Reuse policy: foundations are AST-extracted from the audited prior scripts
(marked [REPLAY] where prior outputs are compared against); everything
else is computed independently here.
"""
import ast
import itertools
import sys

import numpy as np

FAIL = 0
TOTAL = 0


def check(name, cond, detail=''):
    global FAIL, TOTAL
    cond = bool(cond)
    TOTAL += 1
    if not cond:
        FAIL += 1
    print('[%s] %s%s' % ('OK  ' if cond else 'FAIL', name,
                         (' | ' + str(detail)) if detail else ''))
    return cond


def tag(t, msg):
    print('  [%s] %s' % (t, msg))


# ===========================================================================
# SECTION 0 -- foundations: t17 prefix (NS17), t20/t22/t23 helpers, then
# t24's own functions + constants (module-level t24 checks are NOT run)
# ===========================================================================
print('=' * 72)
print('SECTION 0 -- foundations loaded from prior audited scripts')
print('=' * 72)

_lines = open('verification/t17_implication_audit.py').read().split('\n')
_sep = next(i for i, l in enumerate(_lines)
            if l.startswith('# ===') and i > 200)
NS17 = {}
exec('\n'.join(_lines[:_sep]), NS17)
for _k in ('ELEMS', 'IDX', 'mul', 'inv', 'abh', 'ABH', 'Lreg', 'Rreg',
           'rank_f', 'nullspace_f', 'def210', 'build_I', 'blocks_of',
           'theorem_d0', 'Q'):
    globals()[_k] = NS17[_k]            # whitelist only (T17 check NOT taken)
print('  [REPLAY] t17 prefix loaded (0..%d); whitelisted names injected'
      % _sep)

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
for node in _T23_TREE.body:
    if (isinstance(node, ast.FunctionDef)
            and node.name in ('mitm_min_weight', 'min_scalar_weight')):
        exec(compile(ast.Module([node], []), 't23m', 'exec'), globals())
print('  [REPLAY] t20 phys_cols, t22 convH/invH/factor_ds, t23 crafts+MITM')

_T24_TREE = ast.parse(open('verification/t24_independent_audit.py').read())
_T24_CONSTS = {'Q5', 'MYP_ELEMS', 'MY_IDX', 'MY_INV', 'G_A_IDX', 'G_B_IDX',
               'Z_IDX', 'MY_ABH', 'G_A', 'G_B', 'E_A4', 'E_B4', 'ONE_A',
               'ONE_B'}
_T24_SKIP = {'check', 'tag'}          # t24's check/tag would clobber ours


def _assign_names(node):
    out = []
    for t in node.targets:
        if isinstance(t, ast.Name):
            out.append(t.id)
        elif isinstance(t, (ast.Tuple, ast.List)):
            out.extend(e.id for e in t.elts if isinstance(e, ast.Name))
    return out


_nodes = []
for node in _T24_TREE.body:
    if isinstance(node, ast.FunctionDef) and node.name not in _T24_SKIP:
        _nodes.append(node)
    elif (isinstance(node, ast.Assign)
          and any(n in _T24_CONSTS for n in _assign_names(node))):
        _nodes.append(node)
_mod = ast.Module(body=_nodes, type_ignores=[])
ast.fix_missing_locations(_mod)
exec(compile(_mod, 't24defs', 'exec'), globals())
# t24 fills ONE_A/ONE_B via subscript statements (not extracted): redo
ONE_A = np.zeros(8, dtype=np.int64)
ONE_A[G_A[0]] = 1
ONE_B = np.zeros(8, dtype=np.int64)
ONE_B[G_B[0]] = 1
print('  [REPLAY] t24 function definitions + constants extracted')

# ===========================================================================
# PART A -- zero-extension implication
# ===========================================================================
print('\n' + '=' * 72)
print('PART A -- zero-extension implication audit')
print('=' * 72)

print("""
A.1  EXACT CONDITION (derived; fixed H_Z in F^(r x N), I subset [N],
     c in F^N with supp(c) subset I):
     Let S = { y in F^r : y^T H_Z[:,I] = c[I]^T } (nonempty by stmt2) and
     K = ker(H_Z[:,I^c]^T) = { y : y^T H_Z[:,I^c] = 0 }.
     Then
         stmt3 (c in rowspace H_Z)  <=>  S intersect K != emptyset.
     Equivalently, for any particular y0 in S with leakage
     v = y0^T H_Z[:,I^c]:
         stmt3  <=>  v in { z^T H_Z[:,I^c] : z in ker(H_Z[:,I]^T) }.
     PROOF: y in S gives y^T H_Z = (c[I], v_y) on (I, I^c); since
     supp(c) subset I means c[I^c] = 0, y^T H_Z = c^T iff v_y = 0 iff
     y in S intersect K.  Every y in S equals y0 + z with
     z in ker(H_Z[:,I]^T), which yields the equivalent form.  QED.

A.2  COEFFICIENT FORM: writing c[I] = sum_i y_i row_i(H_Z[:,I]), the
     condition is that the coefficient vector y = (y_i) can be chosen so
     that sum_i y_i row_i(H_Z) has zero entries outside I -- i.e. the
     affine space of representing coefficients meets ker(H_Z[:,I^c]^T).

A.3  In general such a choice does NOT exist: exact counterexample
     H_Z = [1 1] (1x2), I = {0}, c = (1, 0).  supp(c) subset I; c[I] = (1)
     lies in rowspace H_Z[:,I] = F (y0 = 1); but rowspace H_Z = {(a,a)} so
     c = (1,0) is NOT in it.  Here S = {1}, K = {0}, S intersect K = 0.""")

Hce = np.array([[1, 1]], dtype=np.int64)
Ice = [0]
cce = np.array([1, 0], dtype=np.int64)
r1 = my_rank(Hce, 5)
r2 = my_rank(np.vstack([Hce, cce.reshape(1, -1)]), 5)
stmt3_ce = (r1 == r2)
# stmt2: c[I] in rowspace H_Z[:,I]
r2_ce = my_rank(np.vstack([Hce[:, Ice], cce[Ice].reshape(1, -1)]), 5)
stmt2_ce = (my_rank(Hce[:, Ice], 5) == r2_ce)
S_ce = [yy for yy in range(5) if (yy * 1 - 1) % 5 == 0]
K_ce = [yy for yy in range(5) if (yy * 1) % 5 == 0]
cond_ce = any(s == k for s in S_ce for k in K_ce)
check('A.1 exact condition on the tiny example: S intersect K is empty',
      not cond_ce, 'S=%s K=%s' % (S_ce, K_ce))
check('A.3 exact counterexample: supp(c) subset I, stmt2 TRUE, stmt3 FALSE '
      '(H_Z=[1 1], I={0}, c=(1,0))',
      stmt2_ce and (not stmt3_ce) and set(np.nonzero(cce)[0]) <= set(Ice),
      'stmt2=%s stmt3=%s ranks %d/%d' % (stmt2_ce, stmt3_ce, r1, r2))
tag('INDEP', 'A.3: the unique restricted representative y0=1 leaks 1 at '
    'the outside-I position; S={1}, K={0} — no valid certificate exists')

# A.4 audit of the T24 claim
_t24_text = open('verification/t24_independent_audit.py').read()
_claim = ('stmt2 (c[I] in rowspace HZ[:,I]) implies stmt3'
          in _t24_text) or ('hence zero-extension of c[I] equals c and '
                            'stmt2' in _t24_text)
check('A.4 T24 source contains the claim "stmt2 => stmt3" via extending '
      'the certificate by zeros', _claim)
print("""A.4  VERDICT: the general implication is FALSE (A.3).  T24's step
     ('zero-extension of c[I] equals c, hence stmt2 implies stmt3:
     extend a certificate by zeros') conflates two extensions: the VECTOR
     identity c = zero-ext(c[I]) (true, T21 E4) with the COEFFICIENT
     certificate y (a row-space representative); y^T H_Z agrees with c on
     I but need not vanish off I.  T24's instance-level stmt3 conclusions
     remain valid — they were verified by independent full-system solves,
     not by this argument — and are re-verified in Part D.""")

print("""A.5  A sufficient structural condition for stmt2 => stmt3 is
     H_Z[:, I^c] = 0 (all rows supported inside I): then every
     representative has zero leakage.  This fails in the audited setting
     (Part D: rank H_Z > rank H_Z[:,I] on all 13).  The condition that
     does hold there is A.1's affine intersection: on all 13 the affine
     set S meets K, and in fact the canonical representative already has
     zero leakage (D.3) -- an instance-level fact, not an implication.""")

# ===========================================================================
# PART B -- physical vs printed reduced
# ===========================================================================
print('\n' + '=' * 72)
print('PART B -- physical H_Z[:,I] vs the PRINTED reduced H_Z[I]')
print('=' * 72)

ZEL = [(0, 0), (2, 0)]


def _g_of_cosets(t):
    """g = h * t^k  <-> (k, h), h in Z, t = i (G_A) or j (G_B)."""
    out = {}
    for k in (0, 1):
        for h in ZEL:
            out[(k, h)] = NS17['mul'](h, t if k else (0, 0))
    return out


def _reblock_L(a_vec, t, idx, q):
    """L(a) on F_q[<subgroup>] (4x4) re-blocked over F_q[Z] -> Z-blocks
    [k_out, k_in, 2].  Paper's L_{G_AB}(a) reading (regular rep in the
    F_q[Z]-basis {1, t})."""
    g_of = _g_of_cosets(t)
    assert len(set(g_of.values())) == 4
    M4 = np.zeros((2, 2, 2, 2), dtype=np.int64)
    for (ko, ho), go in g_of.items():
        for (ki, hi), gi in g_of.items():
            M4[ko, ki, ZEL.index(ho), ZEL.index(hi)] = \
                a_vec[idx[NS17['mul'](go, NS17['inv'](gi))]] % q
    # entry depends only on ho*hi^{-1} (z central) -> Z-block coords
    Zb = np.zeros((2, 2, 2), dtype=np.int64)
    for ko in range(2):
        for ki in range(2):
            for gi_, g in enumerate(ZEL):
                Zb[ko, ki, gi_] = M4[ko, ki, ZEL.index(g), 0]
    return Zb


def _reblock_R(b_vec, t, idx, q):
    """R(b) on F_q[<subgroup>] re-blocked over F_q[Z] -> Z-blocks
    [k_out, k_in, 2]; entry R(b)[go,gi] = b[gi^{-1} go]."""
    g_of = _g_of_cosets(t)
    M4 = np.zeros((2, 2, 2, 2), dtype=np.int64)
    for (ko, ho), go in g_of.items():
        for (ki, hi), gi in g_of.items():
            M4[ko, ki, ZEL.index(ho), ZEL.index(hi)] = \
                b_vec[idx[NS17['mul'](NS17['inv'](gi), go)]] % q
    Zb = np.zeros((2, 2, 2), dtype=np.int64)
    for ko in range(2):
        for ki in range(2):
            for gi_, g in enumerate(ZEL):
                Zb[ko, ki, gi_] = M4[ko, ki, ZEL.index(g), 0]
    return Zb


def expand_z_block(Mz, q):
    """(d1, d2, 2) Z-block matrix -> F_q matrix (2 d1 x 2 d2):
    entry[(k,h_out),(k',h_in)] = Mz[k,k'][h_out * h_in^{-1}]."""
    d1, d2 = Mz.shape[0], Mz.shape[1]
    out = np.zeros((2 * d1, 2 * d2), dtype=np.int64)
    for k in range(d1):
        for kp in range(d2):
            for ho in range(2):
                for hi in range(2):
                    g = NS17['mul'](ZEL[ho], NS17['inv'](ZEL[hi]))
                    v = Mz[k, kp, 0 if g == (0, 0) else 1]
                    out[2 * k + ho, 2 * kp + hi] = v % q
    return out


def build_sharp(A, B, q):
    """Paper's printed definitions, evaluated literally:
    sharpA = [L_{G_AB}(a_ij)^T], Bsharp = [R_{G_AB}(b_ij)].
    Returns Z-block matrices of shapes (mA*lA, mA*lA, 2),
    (mB*lB, mB*lB, 2) with lA = lB = 2."""
    mA, mB = A.shape[0], B.shape[0]
    idxA = {g: k for k, g in enumerate([(0, 0), (1, 0), (2, 0), (3, 0)])}
    idxB = {g: k for k, g in enumerate([(0, 0), (0, 1), (2, 0), (2, 1)])}
    sharp = np.zeros((2 * mA, 2 * mA, 2), dtype=np.int64)
    for i in range(mA):
        for j in range(mA):
            Zb = _reblock_L(A[i, j], (1, 0), idxA, q)   # L on F_q[G_A]
            sharp[2 * i:2 * i + 2, 2 * j:2 * j + 2] = \
                np.transpose(Zb, (1, 0, 2))              # paper: [L^T]
    bsharp = np.zeros((2 * mB, 2 * mB, 2), dtype=np.int64)
    for s in range(mB):
        for t in range(mB):
            bsharp[2 * s:2 * s + 2, 2 * t:2 * t + 2] = \
                _reblock_R(B[s, t], (0, 1), idxB, q)     # R on F_q[G_B]
    return sharp, bsharp


def zkron_X_I(X, n):
    """X (x) I_n for Z-block X (a,b,2)."""
    a, b = X.shape[0], X.shape[1]
    out = np.zeros((a * n, b * n, 2), dtype=np.int64)
    for i in range(a):
        for j in range(b):
            for s in range(n):
                out[i * n + s, j * n + s] = X[i, j]
    return out


def zkron_I_X(X, n):
    """I_n (x) X for Z-block X (a,b,2)."""
    a, b = X.shape[0], X.shape[1]
    out = np.zeros((n * a, n * b, 2), dtype=np.int64)
    for i in range(a):
        for j in range(b):
            for s in range(n):
                out[s * a + i, s * b + j] = X[i, j]
    return out


def partB_instance(rec, label):
    print('\n-- B instance %s --' % label)
    HX, HZ, lab = rec['HX'], rec['HZ'], rec['lab']
    A, B = rec['A'], rec['B']
    mA, mB = rec['mA'], rec['mB']
    IA, IB, I = my_build_I(rec['c'], lab, mA, mB, Q5)
    phys_z = HZ[:, I]
    tag('INDEP', 'physical H_Z[:,I]: shape %s rank %d ; H_Z full %s rank %d '
        '; rank of transpose %d'
        % (phys_z.shape, my_rank(phys_z, Q5), HZ.shape, my_rank(HZ, Q5),
           my_rank(phys_z.T, Q5)))
    # ---- printed reduced, LITERAL ----------------------------------------
    sharp, bsharp = build_sharp(A, B, Q5)
    IA_flat = sorted({j * 2 + k for (j, k) in IA})
    IB_flat = sorted({t * 2 + k for (t, k) in IB})
    shA = sharp[:, IA_flat, :] if IA_flat else np.zeros((2 * mA, 0, 2))
    bSh = bsharp[:, IB_flat, :] if IB_flat else np.zeros((2 * mB, 0, 2))
    # printed HX[I] = [sharpA[IA] (x) I_mB , -I_mA (x) Bsharp[IB]]
    hxb1 = zkron_X_I(shA, mB)
    hxb2 = zkron_I_X(bSh, mA)
    hxb2 = (-hxb2) % Q5
    HXred_Z = np.concatenate([hxb1, hxb2], axis=1)
    # printed HZ[I] = [I_|IA| (x) Bsharp^T[IB] , sharpA^T[IA] (x) I_|IB|]
    bSh_T = np.transpose(bSh, (1, 0, 2))
    shA_T = np.transpose(shA, (1, 0, 2))
    nIA, nIB = len(IA_flat), len(IB_flat)
    hz1 = zkron_I_X(bSh_T, nIA)
    hz2 = zkron_X_I(shA_T, nIB)
    hstack_ok = (hz1.shape[0] == hz2.shape[0])
    HZred_Z = (np.concatenate([hz1, hz2], axis=1)
               if hstack_ok and hz1.size and hz2.size else None)
    HXred = expand_z_block(HXred_Z, Q5)
    HZred = expand_z_block(HZred_Z, Q5) if HZred_Z is not None else None
    tag('INDEP', 'PRINTED reduced (literal): HX[I] over F_q[Z] %s -> '
        'expanded %s ; HZ[I] over F_q[Z] %s -> expanded %s'
        % (HXred_Z.shape, HXred.shape,
           None if HZred_Z is None else HZred_Z.shape,
           None if HZred is None else HZred.shape))
    css_ok = (HXred_Z.shape[1] == (HZred_Z.shape[1]
                                   if HZred_Z is not None else -1))
    tag('INDEP', 'printed CSS column counts over F_q[Z]: HX %d vs HZ %s -> '
        'match=%s ; paper own I-formula needs |IA| lB mB + mA lA |IB| = %d'
        % (HXred_Z.shape[1],
           HZred_Z.shape[1] if HZred_Z is not None else None, css_ok,
           nIA * 2 * mB + mA * 2 * nIB))
    # row-space comparison (same ambient F^{|I|} when cols match)
    eq = sub = None
    if HZred is not None and HZred.shape[1] == phys_z.shape[1]:
        r_p = my_rank(phys_z, Q5)
        r_r = my_rank(HZred, Q5)
        r_st = my_rank(np.vstack([phys_z, HZred]), Q5)
        sub = (r_st == r_p)
        eq = (r_p == r_r and sub)
        tag('INDEP', 'printed HZ[I] expanded %s rank %d vs physical rank %d ; '
            'stacked %d -> subset=%s equal=%s'
            % (HZred.shape, r_r, r_p, r_st, sub, eq))
    # ---- coordinate maps --------------------------------------------------
    # row map: g <-> (pa, qa, h) via ABH (g = i^pa j^qa h): bijective?
    g_map = {g: MY_ABH[g] for g in MYP_ELEMS}
    bijective = (len(set(g_map.values())) == 8 == len(g_map))
    # column map: physical col (reg, slot, g) -> (paper label, z-part h)
    colmap = {}
    for p, (reg, a1, a2, gi) in enumerate(lab):
        g = MYP_ELEMS[gi]
        pa, qa, h = MY_ABH[g]
        if reg == 0:
            label_ = ('A', a1, pa, a2, qa)
        else:
            label_ = ('B', a2, qa, a1, pa)
        colmap.setdefault(label_, []).append(h)
    bi_cols = all(len(v) == len(set(v)) for v in colmap.values())
    tag('INDEP', 'row map g <-> (pa,qa,h) bijective: %s ; column map '
        'labels=%d sum=%d vs |I|=%d injective-per-label=%s'
        % (bijective, len(colmap),
           sum(len(v) for v in colmap.values()), len(I), bi_cols))
    # exact row map inventory (printed for the report):
    tag('INDEP', 'row map: physical (j,t,g) <-> reduced-over-Z (j,t,pa,qa) '
        '+ z-part h (expanded).  col map (A-side): (j,r,g) <-> paper '
        'label (j,pa) in I_A x [lB mB]=(qa-free r, k_B=qa) + h; '
        'B-side: (u,t,g) <-> (t,qa) in I_B x [lA mA] + h.')
    return {'phys': phys_z, 'phys_rank': my_rank(phys_z, Q5),
            'HZred_shape': None if HZred is None else HZred.shape,
            'HZred_rank': None if HZred is None else my_rank(HZred, Q5),
            'css_ok': css_ok, 'bijective': bijective, 'bi_cols': bi_cols,
            'eq': eq, 'sub': sub, 'HXred_shape': HXred.shape,
            'sharp': sharp, 'bsharp': bsharp, 'I': I, 'IA': IA, 'IB': IB,
            'IA_flat': IA_flat, 'IB_flat': IB_flat}


# rebuild the 14 instances exactly as t24 (seed 2301, PAIRS order)
PAIRS_X = [(1, 3), (3, 1), (3, 3), (3, 2), (2, 3),
           (1, 3), (3, 1), (3, 3), (3, 2), (2, 3)]
PAIRS_Y = [(1, 3), (3, 1), (3, 3), (3, 2)]
_rng = np.random.default_rng(2301)
RECS = []
for _k, (mA, mB) in enumerate(PAIRS_X):
    A_, B_, _info = make_cross_craft(mA, mB, _rng, kind='place')
    RECS.append({'tag': 'X-(%d,%d)#%d' % (mA, mB, _k), 'A': A_, 'B': B_,
                 'mA': mA, 'mB': mB})
for _k, (mA, mB) in enumerate(PAIRS_Y):
    A_, B_, _info = make_cross_craft(mA, mB, _rng, kind='two')
    RECS.append({'tag': 'Y-(%d,%d)#%d' % (mA, mB, _k), 'A': A_, 'B': B_,
                 'mA': mA, 'mB': mB})
for _rec in RECS:
    _rec['d'] = my_factor_ds(_rec['A'], _rec['B'], Q5)
    _rec['d0'] = _rec['d'][4]
    _rec['HX'], _rec['HZ'] = my_def210(_rec['A'], _rec['B'], Q5)
    _rec['lab'] = my_lab(_rec['mA'], _rec['mB'], _rec['mA'], _rec['mB'])
    _cap = None if _rec['d0'] is None else max(0, _rec['d0'] // 2 - 1)
    _rec['c'] = _rec['w'] = None
    if _cap is not None and _cap >= 1:
        _w, _c = min_scalar_weight(_rec['HX'], Q5, min(5, _cap))
        _rec['c'], _rec['w'] = _c, _w
    _rec['elig'] = (_rec['c'] is not None and _rec['d0'] is not None
                    and _rec['w'] is not None
                    and _rec['w'] < _rec['d0'] // 2)
ELIG = [r for r in RECS if r['elig']]
check('B.0 [REPLAY] 14 instances rebuilt (seed 2301); exactly 13 eligible',
      len(RECS) == 14 and len(ELIG) == 13,
      'recs=%d elig=%d' % (len(RECS), len(ELIG)))

B_RES = {}
B_RES[ELIG[0]['tag']] = partB_instance(ELIG[0], ELIG[0]['tag'])
_33 = next(r for r in ELIG if r['mA'] == 3 and r['mB'] == 3)
B_RES[_33['tag']] = partB_instance(_33, _33['tag'])

check('B.1 [INDEP] row map g <-> (pa,qa,h) and column maps bijective on '
      'both instances',
      all(v['bijective'] and v['bi_cols'] for v in B_RES.values()))
check('B.2 [INDEP] printed reduced HZ[I] row space DIFFERS from physical '
      'H_Z[:,I] (evaluated literally: not equal)',
      all(v['eq'] is False for v in B_RES.values()),
      {k: (v['HZred_shape'], v['HZred_rank'], v['phys_rank'], v['eq'])
       for k, v in B_RES.items()})
check('B.3 [INDEP] printed CSS column counts mismatch (HX[I] vs HZ[I]) -- '
      'missing l-factors in the printed HX[I]',
      all(v['css_ok'] is False for v in B_RES.values()),
      {k: v['HXred_shape'] for k, v in B_RES.items()})

print("""
B.4  INVENTORY OF MISSING FACTORS (published formulas NOT modified;
     the literal evaluations above are what the checks used):
     (a) TENSOR/l-factors: printed HX[I] = [sharpA[IA] (x) I_mB,
         -I_mA (x) Bsharp[IB]] has |IA| mB + mA |IB| columns over F_q[Z]
         (=4 on (1,3)), while the paper's own I-formula
         I = I_A x [lB mB] disjoint-union I_B x [lA mA] needs
         |IA| lB mB + mA lA |IB| (=8) and the printed HZ[I] has 8 -> the
         printed pair does not share column counts (CSS fails as printed).
         The proof's FULL HX carries (sharpA (x) I_lB) (x) I_mB and
         -I_mA (x) (I_lA (x) Bsharp): the restricted formula dropped the
         lB / lA tensor factors.
     (b) ROW STRUCTURE: printed HZ[I] rows = |IA||IB| = 1 over F_q[Z]
         (2 expanded) vs physical rank 13..22: the full HZ's row index
         (I_{nA} (x) (I_lA (x) Bsharp), ...) was replaced by
         I_{|IA|} (x) ... : all row-side l/m factors are missing.
     (c) SIGN: the proof's full HZ prints a minus on the SECOND block;
         Def 2.10's HZ and the printed HZ[I] have NO minus — the proof
         and the printed/Def forms disagree.
     (d) TRANSPOSE: printed HZ[I] first block uses Bsharp^T (consistent
         with Def 2.10's (Bnatural)^T); the proof's full HZ first block
         uses Bsharp untransposed — disagreement.
     (e) l_A = l_B = 2, |G_AB| = 2 in the Q8 setting; corrected column
         arithmetic: |IA| lB mB + mA lA |IB| = 8 = printed HZ[I] cols, so
         fixing (a) reconciles the CSS columns; rows need the full-HZ
         row count (|G|/|G_AB|) nA mB = 12 over F_q[Z] on (1,3).""")

# --- B.5/B.6 Z-stability + candidate identification ------------------------
print("""
B.5  Z-STABILITY (structural): all Def 2.10 entries are coefficients at
     products like g_p g^{-1}; z is CENTRAL, so diagonal (row, col)
     shifts by z leave entries invariant: (gz)^{-1}(g_p z) = z^{-1}
     g^{-1} g_p z = g^{-1} g_p.  Column sets I are z-stable because
     pa(gz) = pa(g), qa(gz) = qa(g) (ABH).  Numerically: the physical
     row space must be closed under the induced column permutation P_z.""")

_ok_zstab = True
for _rec in ELIG[:4]:
    HZ, lab = _rec['HZ'], _rec['lab']
    I = my_build_I(_rec['c'], lab, _rec['mA'], _rec['mB'], Q5)[2]
    phys_z = HZ[:, I]
    pos = {p: k for k, p in enumerate(I)}
    perm = []
    okp = True
    z = (2, 0)
    for p in I:
        reg, a1, a2, gi = lab[p]
        gz = NS17['mul'](MYP_ELEMS[gi], z)
        gzi = MY_IDX[gz]
        q_ = next((pp for pp, (r2, b1, b2, gi2) in enumerate(lab)
                   if (r2, b1, b2) == (reg, a1, a2) and gi2 == gzi), None)
        if q_ is None or q_ not in pos:
            okp = False
            break
        perm.append(pos[q_])
    if not okp:
        _ok_zstab = False
        tag('INDEP', '%s: I not z-stable' % _rec['tag'])
        continue
    P = np.eye(len(I), dtype=np.int64)[:, perm]
    r0 = my_rank(phys_z, Q5)
    r1_ = my_rank(np.vstack([phys_z, phys_z @ P]), Q5)
    same = (r0 == r1_)
    if not same:
        _ok_zstab = False
    tag('INDEP', '%s rowspace Z-stable: %s (rank %d, stacked %d)'
        % (_rec['tag'], same, r0, r1_))
check('B.5 [INDEP] physical rowspace H_Z[:,I] closed under the central-z '
      'column permutation on 4 instances (structural prerequisite)',
      _ok_zstab)

print("""
B.6  CANDIDATE CORRECTED REDUCED HX[I] (explicitly a candidate, NOT the
     published formula): rows in physical HX order (i,s,g); cols = physical
     I; A-part entry = [s==r] * delta(qa(g),qa(g_p)) *
     sharpA-expansion[(i,pa(g)),(j,pa(g_p))] at (h,h_p);
     B-part entry = -[i==u] * delta(pa(g),pa(g_p)) *
     Bsharp-expansion[(s,qa(g)),(t,qa(g_p))] at (h,h_p).
     Entrywise identity with the physical H_X[:,I] would establish the
     identification at the HX level for that instance.""")


def corrected_HX_candidate(rec):
    HX, lab, A, B = rec['HX'], rec['lab'], rec['A'], rec['B']
    mA, mB = rec['mA'], rec['mB']
    IA, IB, I = my_build_I(rec['c'], lab, mA, mB, Q5)
    sharp, bsharp = build_sharp(A, B, Q5)
    shA_exp = expand_z_block(sharp, Q5)          # (4 mA, 4 mA)
    bsh_exp = expand_z_block(bsharp, Q5)        # (4 mB, 4 mB)
    IA_flat = {j * 2 + k for (j, k) in IA}
    IB_flat = {t * 2 + k for (t, k) in IB}

    def hidx(h):
        # MY_ABH returns the z-part as an int index in {0,1} already
        if isinstance(h, (int, np.integer)):
            return int(h)
        return 0 if h == (0, 0) else 1

    cand = np.zeros((HX.shape[0], len(I)), dtype=np.int64)
    # HX row order: (i, s, g) with i in [mA], s in [mB], g in MYP_ELEMS
    rows = [(i, s, g) for i in range(mA) for s in range(mB)
            for g in MYP_ELEMS]
    assert len(rows) == HX.shape[0]
    for ci, p in enumerate(I):
        reg, a1, a2, gi = lab[p]
        gp = MYP_ELEMS[gi]
        pa_c, qa_c, h_c = MY_ABH[gp]
        if reg == 0:
            j, r = a1, a2
            if j * 2 + pa_c not in IA_flat:
                continue
            for ri, (i, s, g) in enumerate(rows):
                pa_r, qa_r, h_r = MY_ABH[g]
                if s != r or qa_r != qa_c:
                    v = 0
                else:
                    v = shA_exp[4 * i + 2 * pa_r + hidx(h_r),
                                4 * j + 2 * pa_c + hidx(h_c)]
                cand[ri, ci] = v % Q5
        else:
            u, t = a1, a2
            if t * 2 + qa_c not in IB_flat:
                continue
            for ri, (i, s, g) in enumerate(rows):
                pa_r, qa_r, h_r = MY_ABH[g]
                if i != u or pa_r != pa_c:
                    v = 0
                else:
                    v = (-bsh_exp[4 * s + 2 * qa_r + hidx(h_r),
                                  4 * t + 2 * qa_c + hidx(h_c)]) % Q5
                cand[ri, ci] = v % Q5
    return cand, I


_ok_cand = True
_n_cand = 0
for _ri in (ELIG[0], _33):
    try:
        cand0, I0 = corrected_HX_candidate(_ri)
        HX_I0 = _ri['HX'][:, I0]
        same = np.array_equal(cand0 % Q5, HX_I0 % Q5)
        tag('INDEP', 'candidate corrected HX vs physical HX[:,I] on %s: %s '
            '(shapes %s/%s, diffs=%d)'
            % (_ri['tag'], same, cand0.shape, HX_I0.shape,
               int(np.sum(cand0 % Q5 != HX_I0 % Q5))))
        if not same:
            _ok_cand = False
        _n_cand += 1
    except Exception as _e:                      # noqa: BLE001
        tag('INDEP', 'candidate HX test error on %s: %r' % (_ri['tag'], _e))
        _ok_cand = False
check('B.6 candidate corrected reduced HX entrywise equals physical '
      'H_X[:,I] on both instances (identification exists at HX level '
      'there)', _ok_cand and _n_cand == 2, 'tested %d' % _n_cand)

print("""B.7 Because rowspace(H_Z[:,I]) is an F_q[Z]-submodule (B.5), the
     expansion isomorphism F_q[Z]^{|I|/2} -> F^{|I|} carries it onto the
     row space of SOME matrix over F_q[Z]: a reduced representative
     exists and is related to the physical row space by an invertible
     transformation (the expansion iso).  That representative is NOT the
     printed HZ[I] (B.2).""")

# ===========================================================================
# PART C -- rectangular Lemma 3.7
# ===========================================================================
print('\n' + '=' * 72)
print('PART C -- rectangular Lemma 3.7: proof, assumptions, applicability')
print('=' * 72)

print("""
C.1 STATEMENT (own formulation).  H finite abelian, gcd(q,|H|)=1,
     R = F_q[H] commutative semisimple.  A in Mat_{m x n}(R),
     B in Mat_{m' x n'}(R); F_q-expansions A_exp, B_exp have full column
     rank (dim C = 0; equivalently A, B injective as R-modules).  Then
     k = dim ker HX - rank HZ = 0 for the LP complex
     HX = [A (x) I, -I (x) B], HZ = [I (x) B^T, A^T (x) I].  Squareness
     is never used.

C.2 PROOF (independent re-derivation).
     Step 1 (tensor identity): d1 = [A (x) I, -I (x) B] and d2 = HZ^T are
     the differentials of the tensor product C_A (x) C_B of
     C_A: 0 -> R^n -A-> R^m and C_B: 0 -> R^{n'} -B-> R^{m'}
     (entrywise identity verified in T16 A5 for the full matrices; the
     restricted-shape analogue is tested in B.6).
     Step 2 (Kunneth over the FIELD F_q): after expansion both sides are
     complexes of finite-dimensional F_q-spaces, so Tor_1 = 0 over the
     field and
       H_1(C_A (x) C_B) = H_1(C_A) (x) H_0(C_B) (+) H_0(C_A) (x) H_1(C_B),
       hence  k = h1(A) h0(B) + h0(A) h1(B),
     with h1(X) = dim ker X_exp, h0(X) = dim coker X_exp.
     Step 3: full column rank => h1(A) = h1(B) = 0 => k = 0.  QED.
     Semisimplicity of R kills Tor over R itself; over the field expansion
     Tor vanishes for free.  Rectangular shapes enter only via
     m,n,m',n'.""")


def _expand_pairs(X, q):
    """(a, b, 2) Z-matrix -> F_q (2a x 2b)."""
    return expand_z_block(X, q)


_ok_kun = True
_n_kun = 0
_rngk = np.random.default_rng(2503)
for _t in range(40):
    m_ = int(_rngk.integers(1, 4))
    n_ = int(_rngk.integers(1, 4))
    mp_ = int(_rngk.integers(1, 4))
    np_ = int(_rngk.integers(1, 4))
    A_ = _rngk.integers(0, 5, size=(m_, n_, 2)).astype(np.int64)
    B_ = _rngk.integers(0, 5, size=(mp_, np_, 2)).astype(np.int64)
    Aexp = _expand_pairs(A_, Q5)
    Bexp = _expand_pairs(B_, Q5)
    # F_q-tensor of the EXPANDED complexes: identities sized by the
    # expanded degrees (2m', 2m, 2n, 2n')
    HXk = np.hstack([np.kron(Aexp, np.eye(2 * mp_, dtype=np.int64)),
                     -np.kron(np.eye(2 * m_, dtype=np.int64),
                              Bexp)]) % Q5
    HZk = np.hstack([np.kron(np.eye(2 * n_, dtype=np.int64), Bexp.T),
                     np.kron(Aexp.T,
                             np.eye(2 * np_, dtype=np.int64))]) % Q5
    HZk = HZk % Q5
    k_ = (HXk.shape[1] - my_rank(HXk, Q5)) - my_rank(HZk, Q5)
    rA, rB = my_rank(Aexp, Q5), my_rank(Bexp, Q5)
    h1A, h0A = Aexp.shape[1] - rA, Aexp.shape[0] - rA
    h1B, h0B = Bexp.shape[1] - rB, Bexp.shape[0] - rB
    rhs = h1A * h0B + h0A * h1B
    if k_ != rhs:
        _ok_kun = False
        tag('INDEP', 'Kunneth mismatch: k=%d rhs=%d shapes (%d,%d,%d,%d)'
            % (k_, rhs, m_, n_, mp_, np_))
    _n_kun += 1
check('C.3 Kunneth dimension identity k = h1A*h0B + h0A*h1B on %d random '
      'rectangular pairs over F_q[Z] (exact F_5)' % _n_kun, _ok_kun)

print("""
C.4 COEFFICIENT ALGEBRA: the reduced Lemma 3.7 application of Thm 3.8
     lives over F_q[G_AB] with G_AB = Z = {1,z} abelian, |G_AB| = 2
     (F_q[Z] ~= F_q x F_q).  It is NOT F_q[Q8]: the physical entries live
     over F_q[Q8] (non-abelian, dim 8).  Semisimplicity alone is NOT
     sufficient: by Maschke F_q[Q8] is also semisimple (q odd, q does not
     divide 8), yet the lemma needs (i) commutativity so L = R (naturals
     agree) and the factor complexes tensor to the printed LP complex with
     its +/- signs, and (ii) the abelian hypothesis of Lemma 3.7 itself.
     T16 A5 showed the FULL physical HX/HZ equal the tensor differentials
     over F_q[Q8] entrywise, and T16 A6 got k = 0 on full-column-rank
     trials -- the field-Kunneth step is base-field independent, so the
     full complex behaves.  The obstruction is the RESTRICTED matrices:
     H_X[:,I] is a column subset of a tensor product and is not itself of
     the form [A' (x) I, -I (x) B'] for any factors.

C.5 HYPOTHESES OF THE PHYSICAL PARTIAL MATRICES: NOT satisfied as an LP
     pair over an abelian algebra (C.4).  The minimal additional
     hypothesis required for the lemma to apply to H_X[:,I], H_Z[:,I] is
     an IDENTIFICATION: after the exact row/column maps of Part B, the
     physical partial pair must equal the expansion of an LP(A',B') pair
     over F_q[Z] with A', B' full column rank.  B.6 tests the HX half on
     both Part-B instances; B.5/B.7 establish the Z-stability prerequisite.  Whether
     the identification holds for ALL admissible matrices is Part E.""")

# ===========================================================================
# PART D -- all 13 examples
# ===========================================================================
print('\n' + '=' * 72)
print('PART D -- all 13 verified examples')
print('=' * 72)

D_ROWS = []
for _rec in ELIG:
    HX, HZ, lab = _rec['HX'], _rec['HZ'], _rec['lab']
    c = _rec['c']
    IA, IB, I = my_build_I(c, lab, _rec['mA'], _rec['mB'], Q5)
    phys_z = HZ[:, I]
    r_z = my_rank(phys_z, Q5)
    r_zt = my_rank(phys_z.T, Q5)
    r_full = my_rank(HZ, Q5)
    # restricted coefficients (canonical particular solution)
    y0 = my_solve(phys_z.T, c[I], Q5)
    stmt2 = (y0 is not None) and not np.any((phys_z.T @ y0 - c[I]) % Q5)
    # full row combination of the canonical coefficients
    leak0 = -1
    if y0 is not None:
        full0 = (HZ.T @ y0) % Q5
        outside = [full0[p] for p in range(HZ.shape[1]) if p not in set(I)]
        leak0 = int(np.count_nonzero(np.array(outside, dtype=np.int64)))
    # adjusted coefficients eliminating outside-I entries (stmt3)
    y1 = my_solve(HZ.T, c, Q5)
    stmt3 = (y1 is not None) and not np.any((HZ.T @ y1 - c) % Q5)
    leak1 = -1
    if y1 is not None:
        full1 = (HZ.T @ y1) % Q5
        outside1 = [full1[p] for p in range(HZ.shape[1]) if p not in set(I)]
        leak1 = int(np.count_nonzero(np.array(outside1, dtype=np.int64)))
    # A.5 structural condition H_Z[:,I^c] = 0?
    Icomp = [p for p in range(HZ.shape[1]) if p not in set(I)]
    struct_zero = not np.any(HZ[:, Icomp] % Q5)
    # adjusted y1 must also solve the restricted system (member of S)
    inS_y1 = (y1 is not None) and stmt2 and not np.any(
        (phys_z.T @ y1 - c[I]) % Q5)
    D_ROWS.append({'tag': _rec['tag'], 'r_z': r_z, 'r_zt': r_zt,
                   'r_full': r_full, 'stmt2': stmt2, 'stmt3': stmt3,
                   'leak0': leak0, 'leak1': leak1, 'struct': struct_zero,
                   'inS': inS_y1})
    tag('INDEP', '%-11s r(HZ[:,I])=%d r(T)=%d r(HZ)=%d  stmt2=%s stmt3=%s '
        'canonical leak=%d adjusted leak=%d  HZ[:,I^c]=0? %s'
        % (_rec['tag'], r_z, r_zt, r_full, stmt2, stmt3, leak0, leak1,
           struct_zero))

check('D.1 all 13: ranks computed and printed (H_Z[:,I], its transpose '
      'equal, full H_Z)', len(D_ROWS) == 13
      and all(r['r_z'] == r['r_zt'] for r in D_ROWS))
check('D.2 all 13: restricted membership (stmt2) and full membership '
      '(stmt3) both hold with explicit coefficients',
      all(r['stmt2'] and r['stmt3'] for r in D_ROWS))
check('D.3 all 13: the canonical restricted coefficient vector has '
      'ZERO leakage outside I (its full row combination equals c exactly '
      '-- the certificate extends on these instances; NOT a general '
      'argument, cf. A.3)',
      all(r['leak0'] == 0 for r in D_ROWS),
      [r['leak0'] for r in D_ROWS])
check('D.4 all 13: an adjusted coefficient vector (still in S) eliminates '
      'ALL outside-I entries — A.1 affine intersection nonempty',
      all(r['leak1'] == 0 and r['stmt3'] and r['inS'] for r in D_ROWS))
check('D.5 all 13: structural condition H_Z[:,I^c] = 0 is FALSE (the '
      'trivial structural reason does not apply)',
      all(not r['struct'] for r in D_ROWS))
print("""D.6 CONCLUSIONS, separated:
     (1) restricted membership: TRUE 13/13 (coefficients y0 exist).
     (2) full membership:      TRUE 13/13 — with coefficients y1 obtained
         from the full system; on all 13 the canonical restricted y0
         already satisfies it (unique full solution, y0 = y1), so the
         full row combination of the canonical coefficients has NO
         outside-I entries (leak = 0, D.3).
     (3) valid zero-extension: the VECTOR identity c = zero-ext(c[I])
         holds 13/13 (supp(c) subset I, T21 E4), and the canonical
         CERTIFICATE extends on these 13 instances (leak = 0, D.3).
         This is a verified instance-level fact, NOT a general proof:
         A.3 shows stmt2 => stmt3 fails for general (H_Z, I, c), so the
         implication cannot be used as an unchecked proof step.""")

# ===========================================================================
# PART E -- structural theorem? + genuine counterexample search
# ===========================================================================
print('\n' + '=' * 72)
print('PART E -- structural identification vs counterexample search')
print('=' * 72)

print("""E.1 STRUCTURAL ANALYSIS.
     (a) Z-stability of every admissible physical H_X, H_Z is symbolic:
         entries are coefficients at g^{-1} g_p-type products and z is
         central ((gz)^{-1}(g_p z) = g^{-1}g_p); I is z-stable since
         pa(gz)=pa(g), qa(gz)=qa(g).  Verified numerically in B.5.
     (b) Consequence: rowspace(H_Z[:,I]) and ker H_X[:,I] are
         F_q[Z]-submodules of the expanded space (closure verified in
         B.5), so by the expansion isomorphism a reduced-over-F_q[Z]
         representative of each EXISTS and is related to the physical
         object by an invertible transformation (B.7).
     (c) This is NOT the paper's printed identification: the printed
         HZ[I] has the wrong size and a strictly smaller row space (B.2),
         and the printed pair is not CSS-consistent as written (B.3);
         missing factors catalogued in B.4.  Verdicts:
         - printed physical-to-reduced identification: DISPROVED
           (exact dimension/row-space mismatch);
         - existence of a corrected reduced form: SUPPORTED (not claimed
           as a theorem of the paper; the corrected formula differs from
           the published one and was not substituted for it).
     (d) Even with an identification, the zero-extension step of Thm 3.8
         needs A.1's affine-intersection condition, not implied by
         supp(c) subset I alone (A.3 counterexample).""")

print('\n-- E.2 counterexample search (fresh crafts, seeds 2511..2515) --')
_found = []
_n_elig = 0
_n_s23 = 0                       # stmt2 true / stmt3 false
for _seed in range(2511, 2516):
    _rg = np.random.default_rng(_seed)
    _cands = []
    for (mm, nn) in PAIRS_X:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='place')
            _cands.append(('X(%d,%d)' % (mm, nn), A_, B_, mm, nn))
        except Exception:                        # noqa: BLE001
            pass
    for (mm, nn) in PAIRS_Y:
        try:
            A_, B_, _ = make_cross_craft(mm, nn, _rg, kind='two')
            _cands.append(('Y(%d,%d)' % (mm, nn), A_, B_, mm, nn))
        except Exception:                        # noqa: BLE001
            pass
    for (nm, A_, B_, mm, nn) in _cands:
        d_ = my_factor_ds(A_, B_, Q5)
        d0_ = d_[4]
        if d0_ is None or d0_ < 6:
            continue                             # regime: w < floor(d0/2)
        HX_, HZ_ = my_def210(A_, B_, Q5)
        cap_ = d0_ // 2 - 1
        w_, c_ = min_scalar_weight(HX_, Q5, min(5, cap_))
        if c_ is None or w_ is None or not (w_ < d0_ // 2):
            continue
        _n_elig += 1
        lab_ = my_lab(mm, nn, mm, nn)
        I_ = my_build_I(c_, lab_, mm, nn, Q5)[2]
        y0_ = my_solve(HZ_[:, I_].T, c_[I_], Q5)
        s2_ = (y0_ is not None) and not np.any(
            (HZ_[:, I_].T @ y0_ - c_[I_]) % Q5)
        y1_ = my_solve(HZ_.T, c_, Q5)
        s3_ = (y1_ is not None) and not np.any((HZ_.T @ y1_ - c_) % Q5)
        if s2_ and not s3_:
            _n_s23 += 1
            _found.append(('S2notS3', nm, _seed, d0_, int(w_)))
        if not s3_:
            _found.append(('NOMEMB', nm, _seed, d0_, int(w_)))
tag('INDEP', 'E.2 searched %d fresh eligible instances (in-regime, scalar '
    'w < floor(d0/2)); stmt2-true/stmt3-false: %d ; membership failures: %d'
    % (_n_elig, _n_s23,
       len([x for x in _found if x[0] == 'NOMEMB'])))
check('E.2 counterexample search ran with a positive sample (%d fresh '
      'eligible instances)' % _n_elig, _n_elig >= 20, 'got %d' % _n_elig)
if _found:
    print('  [FINDING] COUNTEREXAMPLE CANDIDATES: %s' % _found)
else:
    print('  [FINDING] no counterexample in the fresh sample; combined with '
          'the 13 audited + 14 T22 class-2 instances, the membership '
          'conclusion holds on every sampled in-regime instance.  This is '
          'finite evidence ONLY: the implication stays UNRESOLVED.')
check('E.3 no genuine counterexample found in the fresh search '
      '(absence is NOT a proof)', not _found, str(_found))

# ===========================================================================
# PART F -- final verdict
# ===========================================================================
print('\n' + '=' * 72)
print('PART F -- final verdict')
print('=' * 72)
print("""F.1 zero-extension implication (stmt2 => stmt3 given supp(c) subset I):
    DISPROVED as a general implication (exact counterexample A.3); the
    exact condition is the affine intersection S intersect K != 0 (A.1).
    On the 13 instances stmt3 holds and the canonical certificate even
    extends with zero leakage (D.3) — instance-level fact only.
F.2 physical-to-reduced identification:
    (a) as PRINTED in Thm 3.8: DISPROVED — literal evaluation gives
        mismatched CSS columns (B.3) and a row space for HZ[I] strictly
        smaller than physical (B.2); missing l_A/l_B/transposes/signs
        catalogued (B.4) without modifying the published formula.
    (b) existence of a corrected reduced form: SUPPORTED (Z-stability
        B.5/B.7 + candidate HX identity B.6) — not claimed as a theorem.
F.3 rectangular Lemma 3.7: PROVED as a statement (C.1-C.2 Kunneth over
    the field expansion; C.3 numerical identity; squareness unused).
F.4 applicability to the physical Q8 partial matrices: NOT ESTABLISHED —
    coefficient algebra mismatch (F_q[Q8] non-abelian vs F_q[Z], C.4) and
    column restriction breaks the tensor form; the minimal missing
    hypothesis is the corrected identification (C.5).  No silent
    substitution of reduced for physical was made.
F.5 Q8 distance bound D >= floor(d0/2): NEITHER proved NOR disproved
    (UNRESOLVED) — finite computations do not settle it.""")

print('=' * 72)
print('checks: %d/%d OK, %d FAIL' % (TOTAL - FAIL, TOTAL, FAIL))
print('RESULT: ' + ('ALL %d CHECKS PASSED' % TOTAL if FAIL == 0
                    else '%d CHECKS FAILED' % FAIL))
print('=' * 72)
sys.exit(1 if FAIL else 0)
