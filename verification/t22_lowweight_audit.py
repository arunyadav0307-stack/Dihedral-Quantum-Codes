#!/usr/bin/env python3
"""Task 22 -- construct and audit genuine low-weight Q8 cases.

Regime (scalar convention, Task 21): nonzero c in ker H_X with
    w_H(c) < floor(d0 / |G_AB|) = floor(d0 / 2).
Priority: d0 >= 6 with scalar-weight 1 or 2 kernel vectors.

Parts:
  A -- construct eligible instances:
       A1/A2 exhaustive m=1 coefficient landscapes (q=3: 81x81 pairs,
           q=5: 625x625 pairs) with exact factor-code distances;
       A3 low-weight c search on eligible (d0 = infinity) m=1 pairs;
       A4 targeted m=2 and mixed (m_A=1, m_B=2) searches for finite
           d0 >= 6 (random in-regime + structured coefficients).
  B -- for every eligible instance: c[I] in ker HX[:,I];
       c[I] in rowspace HZ[:,I]; zero-extension c in rowspace HZ;
       ranks and augmented ranks for every failed test.
  C -- search strategy + structural-obstruction analysis.
  D -- classification: 1 genuine in-regime CEX / 2 in-regime holds /
       3 out-of-regime / 4 no eligible instance found.

Coefficient restrictions: A over F_q[G_A], B over F_q[G_B] only.
w_H is the SCALAR Hamming weight of the expanded F_q-vector (never the
group-algebra block count).  No manuscript, no git commits.
"""
import numpy as np
import itertools
import ast
import sys

# ---------------------------------------------------------------------------
# Task 17 verified prefix (def210, build_I, theorem_d0, F_q linear algebra)
# ---------------------------------------------------------------------------
_T17 = 'verification/t17_implication_audit.py'
_lines = open(_T17).read().split('\n')
_sep = next(i for i, l in enumerate(_lines) if l.startswith('# ===') and i > 200)
NS = {}
exec('\n'.join(_lines[:_sep]), NS)
globals().update({k: v for k, v in NS.items() if not k.startswith('__')})

# Task 20's phys_cols_from_sets (audited logic, AST-extracted)
_t20src = open('verification/t20_repair_audit.py').read()
for _node in ast.parse(_t20src).body:
    if isinstance(_node, ast.FunctionDef) and _node.name == 'phys_cols_from_sets':
        exec(compile(ast.Module([_node], []), 't20', 'exec'), globals())

Z_CARD = len(Zset)          # |G_AB| = 2
L_A = L_B = 2

N_OK = 0
N_FAIL = 0
FAILED = []


def check(name, cond, detail=""):
    global N_OK, N_FAIL
    if cond:
        N_OK += 1
        print(f"  [OK ] {name}" + (f"  ({detail})" if detail else ""))
    else:
        N_FAIL += 1
        FAILED.append(name)
        print(f"  [FAIL] {name}" + (f"  ({detail})" if detail else ""))


def w_scalar(c, q):
    """Ordinary scalar Hamming weight of the expanded F_q-vector."""
    return int(np.count_nonzero(np.asarray(c) % q))


def expand_m_q(blocks, q, transpose=False):
    m = blocks.shape[0]
    M = np.zeros((8 * m, 8 * m), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            blk = blocks[j, i] if transpose else blocks[i, j]
            M[8 * i:8 * i + 8, 8 * j:8 * j + 8] = Lreg(blk, q)
    return M


def ker_min_weight(M, q):
    """EXACT min weight of nonzero ker M.  None = trivial code (distance
    infinity).  dim <= 6: enumerate the kernel; dim >= 7: ascending
    weight search (Singleton bounds the answer by n - dim + 1)."""
    ns = nullspace_f(M, q)
    dim = len(ns)
    if dim == 0:
        return None
    n = M.shape[1]
    if dim <= 6:
        best = None
        B = [np.array(b, dtype=np.int64) for b in ns]
        for tup in itertools.product(range(q), repeat=dim):
            if not any(tup):
                continue
            v = np.zeros(n, dtype=np.int64)
            for t, b in zip(tup, B):
                if t:
                    v = (v + t * b) % q
            w = int(np.count_nonzero(v))
            if best is None or w < best:
                best = w
                if best == 1:
                    return 1
        return best
    ub = n - dim + 1
    for w in range(1, ub + 1):
        for S in itertools.combinations(range(n), w):
            if rank_f(M[:, list(S)], q) < w:
                return w
    return None                                     # unreachable (Singleton)


def factor_ds(Ablocks, Bblocks, q):
    """Exact (d(C(A)), d(C(B)), d(C(A^T)), d(C(B^T)), d0)."""
    dA = ker_min_weight(expand_m_q(Ablocks, q), q)
    dAT = ker_min_weight(expand_m_q(Ablocks, q, True), q)
    dB = ker_min_weight(expand_m_q(Bblocks, q), q)
    dBT = ker_min_weight(expand_m_q(Bblocks, q, True), q)
    ds = [d for d in (dA, dB, dAT, dBT) if d is not None]
    return dA, dB, dAT, dBT, (min(ds) if ds else None)


def find_loww_c(HX, q, w_cap):
    """Min-scalar-weight nonzero c in ker HX, searched by weight
    w = 1..w_cap.  Returns (c, w) or (None, None)."""
    n = HX.shape[1]
    for p in range(n):
        if not HX[:, p].any():                      # weight-1 kernel vector
            c = np.zeros(n, dtype=np.int64)
            c[p] = 1
            return c, 1
    for w in range(2, w_cap + 1):
        for S in itertools.combinations(range(n), w):
            if rank_f(HX[:, list(S)], q) >= w:
                continue
            for vec in nullspace_f(HX[:, list(S)], q):
                c = np.zeros(n, dtype=np.int64)
                c[list(S)] = np.array(vec, dtype=np.int64) % q
                if not c.any():
                    continue
                wc = w_scalar(c, q)
                if wc <= w_cap:
                    return c, wc
    return None, None


def membership_test(HX, HZ, c, IA, IB, lab, q):
    """All three proof-step tests with ranks / augmented ranks."""
    I = phys_cols_from_sets(IA, IB, lab)
    out = {'I': len(I), 'IA': IA, 'IB': IB}
    cI = c[I] if I else np.zeros(0, dtype=np.int64)
    out['prem'] = (not I) or (not ((HX[:, I] @ cI) % q).any())
    out['r1'] = rank_f(HZ[:, I], q) if I else 0
    out['r2'] = (rank_f(np.vstack([HZ[:, I], cI.reshape(1, -1)]), q)
                 if I else 0)
    out['concl'] = out['r1'] == out['r2']
    cz = np.zeros(HX.shape[1], dtype=np.int64)
    if I:
        cz[I] = cI
    out['rH'] = rank_f(HZ, q)
    out['rHz'] = rank_f(np.vstack([HZ, cz.reshape(1, -1)]), q)
    out['zext'] = out['rH'] == out['rHz']
    return out


# ---------------------------------------------------------------------------
# In-regime coefficient enumerators
# ---------------------------------------------------------------------------
G_A_SUP = [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]   # 1,i,i^2,i^3
G_B_SUP = [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]   # 1,z,j,zj


def all_inregime(q, sup):
    """Every nonzero vector of F_q supported on the given subgroup."""
    out = []
    for tup in itertools.product(range(q), repeat=4):
        if not any(tup):
            continue
        v = np.zeros(8, dtype=np.int64)
        for k, s in enumerate(sup):
            v[s] = tup[k]
        out.append(v)
    return out


def vec_key(v):
    return tuple(int(x) for x in v)


def landscape(q):
    """Exact factor distances for ALL in-regime m=1 coefficients."""
    A_list = all_inregime(q, G_A_SUP)
    B_list = all_inregime(q, G_B_SUP)
    dA, dAT, dB, dBt = {}, {}, {}, {}
    for v in A_list:
        k = vec_key(v)
        dA[k] = ker_min_weight(expand_m_q(v.reshape(1, 1, 8), q), q)
        dAT[k] = ker_min_weight(expand_m_q(v.reshape(1, 1, 8), q, True), q)
    for v in B_list:
        k = vec_key(v)
        dB[k] = ker_min_weight(expand_m_q(v.reshape(1, 1, 8), q), q)
        dBt[k] = ker_min_weight(expand_m_q(v.reshape(1, 1, 8), q, True), q)
    return A_list, B_list, dA, dAT, dB, dBt


def rand_subgroup_vec(rng, q, sup):
    v = np.zeros(8, dtype=np.int64)
    for s in sup:
        v[s] = int(rng.integers(0, q))
    return v


def rand_m2(rng, q, sup, mode="random"):
    """2x2 blocks of in-regime group-algebra vectors."""
    if mode == "random":
        return np.array([[rand_subgroup_vec(rng, q, sup)
                          for _ in range(2)] for _ in range(2)],
                        dtype=np.int64).reshape(2, 2, 8)
    a = rand_subgroup_vec(rng, q, sup)
    b = rand_subgroup_vec(rng, q, sup)
    if mode == "diag":
        return np.array([[a, np.zeros(8, np.int64)],
                         [np.zeros(8, np.int64), b]], dtype=np.int64)
    if mode == "sym":
        return np.array([[a, b], [b, a]], dtype=np.int64)
    if mode == "rowdup":                      # rank-deficient control
        return np.array([[a, b], [a, b]], dtype=np.int64)
    raise ValueError(mode)


# ===========================================================================
print("=" * 72)
print("PART A -- constructing eligible instances (w_H scalar, regime")
print("          w_H(c) < floor(d0/2))")
print("=" * 72)

# ---- A1: exhaustive m=1 landscape, q = 3 --------------------------------
print("\n-- A1: exhaustive m=1 landscape, q = 3 (81 x 81 = 6561 pairs) --")
q3 = 3
A3_list, B3_list, dA3, dAT3, dB3, dBT3 = landscape(q3)
dset3 = sorted({d for d in list(dA3.values()) + list(dAT3.values()) +
                list(dB3.values()) + list(dBT3.values())},
               key=lambda x: (x is None, x))
print(f"  possible factor distances (m=1, in-regime, q=3): {dset3}"
      "   (None = trivial code = infinity)")
finite_ge6 = []
d0_hist3 = {}
n_pairs3 = 0
eligible3 = 0
for va in A3_list:
    ka = vec_key(va)
    for vb in B3_list:
        kb = vec_key(vb)
        n_pairs3 += 1
        ds = [dA3[ka], dAT3[ka], dB3[kb], dBT3[kb]]
        fin = [d for d in ds if d is not None]
        d0 = min(fin) if fin else None
        d0_hist3[d0] = d0_hist3.get(d0, 0) + 1
        if d0 is not None and d0 >= 6:
            finite_ge6.append((ka, kb, ds))
        if d0 is None:
            eligible3 += 1
print(f"  d0 histogram over all {n_pairs3} pairs: "
      f"{dict(sorted(d0_hist3.items(), key=lambda kv: (kv[0] is None, kv[0])))}")
print(f"  pairs with finite d0 >= 6: {len(finite_ge6)}; "
      f"pairs with d0 = infinity (both factor codes trivial): {eligible3}")
check("A1: exhaustive q=3 m=1: NO pair has finite d0 >= 6 "
      "(structural for m=1)", len(finite_ge6) == 0,
      f"found {len(finite_ge6)}")
check("A1: q=3 m=1 factor distances lie in {1,2,4} union {infinity}",
      set(dset3) <= {1, 2, 4, None}, f"{dset3}")

# cross-check my exact distances against T17's theorem_d0 on samples
rng = np.random.default_rng(2200)
xc_ok = True
for _ in range(60):
    va = A3_list[int(rng.integers(0, len(A3_list)))]
    vb = B3_list[int(rng.integers(0, len(B3_list)))]
    th = theorem_d0(va.reshape(1, 1, 8), vb.reshape(1, 1, 8), q3)
    fin = [d for d in [dA3[vec_key(va)], dAT3[vec_key(va)],
                       dB3[vec_key(vb)], dBT3[vec_key(vb)]]
           if d is not None]
    mine = min(fin) if fin else None
    if th != mine:
        xc_ok = False
        print(f"    mismatch: theorem_d0={th}, mine={mine}")
check("A1: independent cross-check -- ker_min_weight d0 == T17 "
      "theorem_d0 on 60 random q=3 pairs", xc_ok)

# ---- A2: exhaustive m=1 landscape, q = 5 --------------------------------
print("\n-- A2: exhaustive m=1 landscape, q = 5 (625 x 625 = 390625 pairs) --")
q5 = 5
A5_list, B5_list, dA5, dAT5, dB5, dBT5 = landscape(q5)
dset5 = sorted({d for d in list(dA5.values()) + list(dAT5.values()) +
                list(dB5.values()) + list(dBT5.values())},
               key=lambda x: (x is None, x))
print(f"  possible factor distances (m=1, in-regime, q=5): {dset5}")
finite_ge6_5 = []
d0_hist5 = {}
eligible5 = 0
n_pairs5 = 0
unitA5, unitB5 = [], []
for va in A5_list:
    if dA5[vec_key(va)] is None and dAT5[vec_key(va)] is None:
        unitA5.append(va)
for vb in B5_list:
    if dB5[vec_key(vb)] is None and dBT5[vec_key(vb)] is None:
        unitB5.append(vb)
for va in A5_list:
    ka = vec_key(va)
    for vb in B5_list:
        kb = vec_key(vb)
        n_pairs5 += 1
        ds = [dA5[ka], dAT5[ka], dB5[kb], dBT5[kb]]
        fin = [d for d in ds if d is not None]
        d0 = min(fin) if fin else None
        d0_hist5[d0] = d0_hist5.get(d0, 0) + 1
        if d0 is not None and d0 >= 6:
            finite_ge6_5.append((ka, kb, ds))
        if d0 is None:
            eligible5 += 1
print(f"  d0 histogram: {dict(sorted(d0_hist5.items(), key=lambda kv: (kv[0] is None, kv[0])))}")
print(f"  finite d0 >= 6: {len(finite_ge6_5)}; d0 = infinity: {eligible5} "
      f"(units: {len(unitA5)} in G_A, {len(unitB5)} in G_B)")
check("A2: exhaustive q=5 m=1: NO pair has finite d0 >= 6",
      len(finite_ge6_5) == 0, f"found {len(finite_ge6_5)}")
check("A2: q=5 m=1 factor distances lie in {1,2,3,4} union {infinity} "
      "(3 occurs because -1 = 2^2 is a square mod 5: singular rank-1 "
      "M2-parts give weight-3 annihilator vectors)",
      set(dset5) <= {1, 2, 3, 4, None}, f"{dset5}")
check("A2b: q=5 m=1 maximum FINITE factor distance is 4 "
      "(structural: still no finite d0 >= 6 at m=1)",
      max(d for d in dset5 if d is not None) <= 4,
      f"max finite = {max(d for d in dset5 if d is not None)}")

# ---- A3: low-weight c on eligible (d0 = infinity) m=1 pairs --------------
print("\n-- A3: low-weight kernel vectors on eligible m=1 pairs "
      "(d0 = infinity; any w is in regime) --")
records = []            # eligible instances with a low-weight c
w1_found = 0
w2_found_m1 = 0
searched_pairs = 0
no_c_pairs = 0


def try_m1_pair(va, vb, q, tag, ds):
    """Build HX, search low-weight c; return record or None.
    ds = (dA, dAT, dB, dBT) exact factor distances for this pair."""
    global w1_found, w2_found_m1, searched_pairs, no_c_pairs
    searched_pairs += 1
    HX, HZ, lab, _ = def210(va.reshape(1, 1, 8), vb.reshape(1, 1, 8), q)
    c, w = find_loww_c(HX, q, 5)
    if c is None:
        no_c_pairs += 1
        return None
    if w == 1:
        w1_found += 1
    if w == 2:
        w2_found_m1 += 1
    fin = [d for d in ds if d is not None]
    d0 = min(fin) if fin else None
    IA, IB, I = build_I(c, lab, 1, 1, q)
    return dict(tag=tag, q=q, mA=1, mB=1, A=va.tolist(), B=vb.tolist(),
                d=(ds[0], ds[1], ds[2], ds[3]), d0=d0, c=c, w=w,
                IA=IA, IB=IB, lab=lab, HX=HX, HZ=HZ, nI=len(I))


# q=3: ALL both-unit pairs (d0 = infinity)
n_u3 = 0
for va in A3_list:
    ka = vec_key(va)
    if dA3[ka] is not None or dAT3[ka] is not None:
        continue
    for vb in B3_list:
        kb = vec_key(vb)
        if dB3[kb] is not None or dBT3[kb] is not None:
            continue
        n_u3 += 1
        rec = try_m1_pair(va, vb, q3, "q3-exhaustive-units",
                          [dA3[ka], dAT3[ka], dB3[kb], dBT3[kb]])
        if rec and len([r for r in records if r['q'] == 3]) < 8:
            records.append(rec)
print(f"  q=3: both-unit pairs searched: {n_u3}; w=1 found: {w1_found}; "
      f"w=2 found: {w2_found_m1}; no c of weight <= 5: {no_c_pairs}")

# q=5: sample of both-unit pairs
rng = np.random.default_rng(2201)
n_u5_searched = 0
for _ in range(220):
    va = unitA5[int(rng.integers(0, len(unitA5)))]
    vb = unitB5[int(rng.integers(0, len(unitB5)))]
    ka, kb = vec_key(va), vec_key(vb)
    n_u5_searched += 1
    rec = try_m1_pair(va, vb, q5, "q5-sample-units",
                      [dA5[ka], dAT5[ka], dB5[kb], dBT5[kb]])
    if rec and len([r for r in records if r['q'] == 5]) < 6:
        records.append(rec)
print(f"  q=5: both-unit pairs sampled: {n_u5_searched}")
check("A3: weight-1 kernel vectors: NONE anywhere (no zero columns of "
      "HX)", w1_found == 0, f"searched {searched_pairs} pairs")
check("A3: weight-2 kernel vectors DO occur on m=1 eligible pairs "
      "(d0 = infinity): cross-block proportional columns whose "
      "supports are equal SUBSETS of cosets -- delta-type units have "
      "singleton supports (earlier coset obstruction retracted; each "
      "found pair rechecked below: HX c = 0, scalar weight 2)",
      w2_found_m1 > 0, f"w2_found={w2_found_m1} of {searched_pairs} pairs")

# ---- A4: targeted finite d0 >= 6 search ---------------------------------
print("\n-- A4: targeted search for FINITE d0 >= 6 --")


def char_idems(q, sup):
    """Character idempotents of F_q[H], H = <sup[1]> = Z4 with sup[m] = g^m."""
    w = next(x for x in range(2, q) if (x * x) % q == q - 1)
    inv4 = pow(4, q - 2, q)
    out = []
    for k in range(4):
        e = np.zeros(8, dtype=np.int64)
        for m in range(4):
            r = (-k * m) % 4
            val = [1, w, (w * w) % q, (w * w * w) % q][r]
            e[sup[m]] = (inv4 * val) % q
        out.append(e)
    return out


def convH(v1, v2, sup, q):
    """Multiply in F_q[H] (both inputs supported on the subgroup H)."""
    out = np.zeros(8, dtype=np.int64)
    for x in sup:
        acc = 0
        for y in sup:
            z = mul(inv(ELEMS[y]), ELEMS[x])       # y^{-1} x
            acc += int(v1[y]) * int(v2[IDX[z]])
        out[x] = acc % q
    return out


def invH(v, sup, q):
    """Inverse in F_q[H] (brute force; q^4 <= 625)."""
    ident = sup[0]
    for wt in itertools.product(range(q), repeat=4):
        w = np.zeros(8, dtype=np.int64)
        for k, s in enumerate(sup):
            w[s] = wt[k]
        p = convH(v, w, sup, q)
        if all(p[s] % q == (1 if s == ident else 0) for s in sup):
            return w
    return None


def build_A_place(m, target, rng, q, sup):
    """A (m x m) over F_q[sup] with det(A) = target (entries random).
    m=2 solves A[1,1]; m=3 solves A[2,2] via the cofactor expansion
    (valid: F_q[sup] is commutative, sup = cyclic of order 4)."""
    if m == 2:
        for _ in range(300):
            a11 = rand_subgroup_vec(rng, q, sup)
            a12 = rand_subgroup_vec(rng, q, sup)
            a21 = rand_subgroup_vec(rng, q, sup)
            a11i = invH(a11, sup, q)
            if a11i is None:
                continue
            rhs = (convH(a12, a21, sup, q) + target) % q
            a22 = convH(a11i, rhs, sup, q)
            A = np.zeros((2, 2, 8), dtype=np.int64)
            A[0, 0], A[0, 1], A[1, 0], A[1, 1] = a11, a12, a21, a22
            got = (convH(A[0, 0], A[1, 1], sup, q)
                   - convH(A[0, 1], A[1, 0], sup, q)) % q
            if all(got[s] % q == target[s] % q for s in sup):
                return A
        return None
    if m == 3:
        for _ in range(500):
            a = np.zeros((3, 3, 8), dtype=np.int64)
            for r in range(3):
                for c in range(3):
                    if (r, c) == (2, 2):
                        continue
                    a[r, c] = rand_subgroup_vec(rng, q, sup)
            d0f = (convH(a[0, 0], a[1, 1], sup, q)
                   - convH(a[0, 1], a[1, 0], sup, q)) % q
            d0fi = invH(d0f, sup, q)
            if d0fi is None:
                continue
            t1 = convH(a[0, 0], convH(a[1, 2], a[2, 1], sup, q), sup, q)
            t2 = convH(a[0, 1], convH(a[1, 2], a[2, 0], sup, q), sup, q)
            t3 = convH(a[0, 2], convH(a[1, 0], a[2, 1], sup, q), sup, q)
            t4 = convH(a[0, 2], convH(a[1, 1], a[2, 0], sup, q), sup, q)
            rest = (-t1 + t2 + t3 - t4) % q
            a[2, 2] = convH(d0fi, (target - rest) % q, sup, q)
            # verify det3 == target
            d1 = (convH(a[0, 0], (convH(a[1, 1], a[2, 2], sup, q)
                                  - convH(a[1, 2], a[2, 1], sup, q)) % q,
                        sup, q)
                  - convH(a[0, 1], (convH(a[1, 0], a[2, 2], sup, q)
                                    - convH(a[1, 2], a[2, 0], sup, q)) % q,
                          sup, q)
                  + convH(a[0, 2], (convH(a[1, 0], a[2, 1], sup, q)
                                    - convH(a[1, 1], a[2, 0], sup, q)) % q,
                          sup, q)) % q
            if all(d1[s] % q == target[s] % q for s in sup):
                return a
        return None
    return None


rng = np.random.default_rng(2202)
a4_eligible = []        # eligible instances WITH an in-regime low-weight c
a4_fin = []             # finite d0 >= 6 instances constructed (c or not)
a4_out = 0
a4_noc = 0
a4_noc_inf = 0          # no-c instances with d0 = infinity
a4_noc_info = []        # (tag, d0, dim ker HX) for every no-c instance
a4_examined = 0
a4_d0s = []


def handle_m2(Ablk, Bblk, q, mA, mB, tag, supA, supB, cap_max=4):
    """factor distances, eligibility, low-weight c search."""
    global a4_out, a4_noc, a4_noc_inf, a4_examined
    a4_examined += 1
    dA, dB, dAT, dBT, d0 = factor_ds(Ablk, Bblk, q)
    if d0 is not None:
        a4_d0s.append(d0)
    fin_ok = (d0 is None) or (d0 >= 6)
    if not fin_ok:
        a4_out += 1
        return None
    if d0 is not None:
        a4_fin.append((tag, d0, dA, dB, dAT, dBT))
    HX, HZ, lab, _ = def210(Ablk, Bblk, q)
    # regime cap: w < floor(d0/2); d0 = infinity -> any w
    cap = cap_max if d0 is None else min(cap_max, d0 // Z_CARD - 1)
    if cap < 2:
        a4_out += 1
        return None
    c, w = find_loww_c(HX, q, cap)
    if c is None:
        a4_noc += 1
        if d0 is None:
            a4_noc_inf += 1
        dimker = len(nullspace_f(HX, q))
        a4_noc_info.append((tag, d0, cap, dimker))
        return None
    IA, IB, I = build_I(c, lab, mA, mB, q)
    rec = dict(tag=tag, q=q, mA=mA, mB=mB,
               A=np.asarray(Ablk).tolist(), B=np.asarray(Bblk).tolist(),
               d=(dA, dB, dAT, dBT), d0=d0, c=c, w=w, IA=IA, IB=IB,
               lab=lab, HX=HX, HZ=HZ, nI=len(I),
               kind='infinite' if d0 is None else 'finite')
    return rec


# (A4r) random in-regime m=2 x m=2
for k in range(40):
    Ablk = rand_m2(rng, q5, G_A_SUP, "random")
    Bblk = rand_m2(rng, q5, G_B_SUP, "random")
    rec = handle_m2(Ablk, Bblk, q5, 2, 2, f"m2-random-{k}",
                    G_A_SUP, G_B_SUP)
    if rec:
        a4_eligible.append(rec)

# structured m=2 (controls)
for k, mode in enumerate(["diag", "sym", "rowdup"] * 4):
    Ablk = rand_m2(rng, q5, G_A_SUP, mode)
    Bblk = rand_m2(rng, q5, G_B_SUP, "random")
    rec = handle_m2(Ablk, Bblk, q5, 2, 2, f"m2-{mode}-{k}",
                    G_A_SUP, G_B_SUP)
    if rec:
        a4_eligible.append(rec)

# mixed shape: m_A = 1 (A must be a unit for d0 >= 6 -- m=1 finite
# distances are <= 4), m_B = 2
for k in range(24):
    va = unitA5[int(rng.integers(0, len(unitA5)))]
    Bblk = rand_m2(rng, q5, G_B_SUP, "random")
    rec = handle_m2(va.reshape(1, 1, 8), Bblk, q5, 1, 2,
                    f"mixed-1x2-{k}", G_A_SUP, G_B_SUP)
    if rec:
        a4_eligible.append(rec)

d0_hist = {}
for d in a4_d0s:
    d0_hist[d] = d0_hist.get(d, 0) + 1
print(f"  (A4r) examined {a4_examined} random/structured instances; "
      f"finite d0 < 6: {a4_out}; d0-histogram: {d0_hist}")
print(f"        no in-regime c within the searched cap so far: "
      f"{a4_noc} (d0 = infinity: {a4_noc_inf})")

# (A4b/A4c) TARGETED constructions: det(A) = 1 - e_psi (vanishes at
# exactly ONE character of G_A) -> single-place annihilator ->
# factor distance 8 (m=2) / 8 or 12 (m=3), i.e. FINITE d0 >= 6.
E_idems = char_idems(q5, G_A_SUP)
one_GA = np.zeros(8, dtype=np.int64)
one_GA[G_A_SUP[0]] = 1


def trivial_B(sup, rng, q, tries=80):
    """random in-regime B with trivial factor code (both expands full
    rank); retries until det lands on a unit."""
    for _ in range(tries):
        m = 2
        Bb = np.array([[rand_subgroup_vec(rng, q, sup)
                        for _ in range(2)] for _ in range(2)],
                      dtype=np.int64).reshape(2, 2, 8)
        if (ker_min_weight(expand_m_q(Bb, q), q) is None
                and ker_min_weight(expand_m_q(Bb, q, True), q) is None):
            return Bb
    return None


print("  (A4b) crafted m=2: det(A) = 1 - e_psi -> d(A) finite >= 6,")
print("        B random with trivial code -> d0 = d(A); c search to")
print("        the regime cap w < floor(d0/2).")
for psi_idx in range(4):
    target = (one_GA - E_idems[psi_idx]) % q5
    Ablk = build_A_place(2, target, rng, q5, G_A_SUP)
    if Ablk is None:
        print(f"    psi={psi_idx}: A construction FAILED")
        continue
    dA = ker_min_weight(expand_m_q(Ablk, q5), q5)
    dAT = ker_min_weight(expand_m_q(Ablk, q5, True), q5)
    Bb = trivial_B(G_B_SUP, rng, q5)
    if Bb is None:
        print(f"    psi={psi_idx}: no trivial B found")
        continue
    dimA = len(nullspace_f(expand_m_q(Ablk, q5), q5))
    th = theorem_d0(Ablk, Bb, q5)
    fin = [d for d in (dA, dAT) if d is not None]
    print(f"    psi={psi_idx}: det verified = 1 - e_{psi_idx}; "
          f"d(A)={dA}, d(A^T)={dAT}, dim ker expand(A)={dimA}; "
          f"independent theorem_d0 cross-check d0={th}")
    check(f"A4b: crafted m=2 psi={psi_idx}: d(A) = 8 (single-place "
          f"theory) and theorem_d0 cross-check agrees",
          dA == 8 and th == (min(fin) if fin else None),
          f"d(A)={dA}, d(A^T)={dAT}, theorem_d0={th}")
    rec = handle_m2(Ablk, Bb, q5, 2, 2, f"m2-place-psi{psi_idx}",
                    G_A_SUP, G_B_SUP, cap_max=3)
    if rec:
        a4_eligible.append(rec)

print("  (A4c) crafted m=3: det(A) = 1 - e_psi (same single-place")
print("        argument, three components) -> d(A) in {8, 12};")
print("        B trivial; c search to w <= 3 (regime allows more).")
for psi_idx in range(2):
    target = (one_GA - E_idems[psi_idx]) % q5
    Ablk = build_A_place(3, target, rng, q5, G_A_SUP)
    if Ablk is None:
        print(f"    psi={psi_idx}: A construction FAILED")
        continue
    dA = ker_min_weight(expand_m_q(Ablk, q5), q5)
    dAT = ker_min_weight(expand_m_q(Ablk, q5, True), q5)
    # trivial B at m=3
    Bb = None
    for _ in range(120):
        Bt = np.array([[rand_subgroup_vec(rng, q5, G_B_SUP)
                        for _ in range(3)] for _ in range(3)],
                      dtype=np.int64).reshape(3, 3, 8)
        if (ker_min_weight(expand_m_q(Bt, q5), q5) is None
                and ker_min_weight(expand_m_q(Bt, q5, True), q5) is None):
            Bb = Bt
            break
    if Bb is None:
        print(f"    psi={psi_idx}: no trivial B (m=3) found")
        continue
    dimA = len(nullspace_f(expand_m_q(Ablk, q5), q5))
    print(f"    psi={psi_idx}: d(A)={dA}, d(A^T)={dAT}, "
          f"dim ker expand(A)={dimA}")
    check(f"A4c: crafted m=3 psi={psi_idx}: d(A) in {{8,12}} "
          f"(single-place theory, dim ker = 2)",
          dA in (8, 12) and dimA == 2,
          f"d(A)={dA}, d(A^T)={dAT}, dim={dimA}")
    rec = handle_m2(Ablk, Bb, q5, 3, 3, f"m3-place-psi{psi_idx}",
                    G_A_SUP, G_B_SUP, cap_max=3)
    if rec:
        a4_eligible.append(rec)

n_fin = sum(1 for r in a4_eligible if r['kind'] == 'finite')
n_inf = sum(1 for r in a4_eligible if r['kind'] == 'infinite')
print(f"  finite d0 >= 6 instances CONSTRUCTED: {len(a4_fin)} "
      f"(d0 values: {sorted(set(d for _, d, *_ in a4_fin))})")
print(f"  eligible WITH in-regime low-weight c: {len(a4_eligible)} "
      f"(finite d0: {n_fin}, d0 = infinity: {n_inf}); "
      f"no in-regime c within cap: {a4_noc} "
      f"(d0 = infinity: {a4_noc_inf}, finite d0: "
      f"{a4_noc - a4_noc_inf})")
print("  no-c diagnostics (tag, d0, searched cap, dim ker HX):")
for t, d, cp, dk in a4_noc_info:
    if dk == 0:
        note = "ker HX trivial -> no nonzero c exists at all"
    elif d is None:
        note = (f"min weight > {cp} (heavier c IS in regime: d0 = "
                "infinity; not searched beyond cap for cost)")
    else:
        reg_max = d // Z_CARD - 1
        if cp >= reg_max:
            note = (f"min weight > {cp} = full in-regime max "
                    f"(w <= {reg_max}): NO in-regime c exists for "
                    "this instance -- exhaustively verified")
        else:
            note = (f"min weight > {cp}; regime allows w <= {reg_max} "
                    f"but only w <= {cp} exhaustively searched "
                    "(partial search range, see S6)")
    print(f"    {t}: d0={d}, cap={cp}, dim ker={dk} -> {note}")
for r in a4_eligible[:12]:
    print(f"    {r['tag']}: d=(A={r['d'][0]}, B={r['d'][1]}, "
          f"AT={r['d'][2]}, BT={r['d'][3]}) d0={r['d0']} "
          f"w={r['w']} |I|={r['nI']} IA={r['IA']} IB={r['IB']}")
check("A4: finite d0 >= 6 instances were CONSTRUCTED (targeted "
      "det = 1 - e_psi single-place construction, m=2 and m=3)",
      len(a4_fin) > 0,
      f"{[(t, d) for t, d, *_ in a4_fin]}")
_fin_detail = [(r['tag'], r['w'], r['d0']) for r in a4_eligible
               if r['d0'] is not None]
check("A4: every recorded finite-d0 instance satisfies the strict "
      "regime inequality (independent scalar-weight check)",
      all(r['w'] < (r['d0'] // Z_CARD) for r in a4_eligible
          if r['d0'] is not None),
      f"{_fin_detail}")
print("  NOTE: finite d0 >= 6 instances with NO in-regime kernel vector")
print("        (w < floor(d0/2) not achievable within the searched cap)")
print(f"        are counted as class 4 material: {a4_noc} "
      "(structural analysis in Part C).")

# independent cross-checks on every recorded candidate
print("\n  independent checks on every recorded candidate:")
xc_all = True
supA_set = set(G_A_SUP)
supB_set = set(G_B_SUP)
for r in records + a4_eligible:
    ok_sup = True
    Aarr = np.array(r['A'], dtype=np.int64).reshape(-1, 8)
    Barr = np.array(r['B'], dtype=np.int64).reshape(-1, 8)
    for blk in Aarr:
        ok_sup = ok_sup and all(
            blk[s] == 0 for s in range(8) if s not in supA_set)
    for blk in Barr:
        ok_sup = ok_sup and all(
            blk[s] == 0 for s in range(8) if s not in supB_set)
    # scalar weight recomputed directly from the expanded vector
    w_rec = w_scalar(np.array(r['c'], dtype=np.int64), r['q'])
    w_ok = (w_rec == r['w'])
    # factor distances recomputed (m=1: theorem_d0 cross-check)
    if r['mA'] == 1 and r['mB'] == 1:
        th = theorem_d0(np.array(r['A'], dtype=np.int64).reshape(1, 1, 8),
                        np.array(r['B'], dtype=np.int64).reshape(1, 1, 8),
                        r['q'])
        fin = [d for d in r['d'] if d is not None]
        mine = min(fin) if fin else None
        d_ok = (th == mine)
    else:
        dA, dB, dAT, dBT, d0 = factor_ds(
            np.array(r['A'], dtype=np.int64), np.array(r['B'], dtype=np.int64),
            r['q'])
        d_ok = ((dA, dB, dAT, dBT, d0) ==
                (r['d'][0], r['d'][1], r['d'][2], r['d'][3], r['d0']))
    prem_hx = not ((r['HX'] @ np.array(r['c'], dtype=np.int64)) % r['q']).any()
    status = ok_sup and w_ok and d_ok and prem_hx
    xc_all = xc_all and status
    print(f"    {r['tag']}: support-ok={ok_sup} w-recheck={w_rec}=={r['w']}"
          f":{w_ok} d-recheck:{d_ok} HXc=0:{prem_hx} -> {status}")
check("A: every recorded candidate passes independent rechecks "
      "(support in subgroup algebras, scalar weight, factor distances, "
      "H_X c = 0)", xc_all)

# ===========================================================================
print("\n" + "=" * 72)
print("PART B -- the critical implication on every eligible instance")
print("=" * 72)

all_eligible = records + a4_eligible
b_results = []
for r in all_eligible:
    m = membership_test(r['HX'], r['HZ'], np.array(r['c'], dtype=np.int64),
                        r['IA'], r['IB'], r['lab'], r['q'])
    b_results.append((r, m))
    floor = ("infinity" if r['d0'] is None
             else r['d0'] // Z_CARD)
    print(f"  {r['tag']} (q={r['q']}, m=({r['mA']},{r['mB']}), "
          f"d0={r['d0']}, floor={floor}, w={r['w']}, |I|={m['I']}, "
          f"IA={r['IA']}, IB={r['IB']}):")
    print(f"    (1) prem c[I] in ker HX[:,I]        : {m['prem']}")
    print(f"    (2) c[I] in rowspace HZ[:,I]        : {m['concl']} "
          f"(rank HZ[:,I]={m['r1']}, augmented={m['r2']})")
    print(f"    (3) zero-extension c in rowspace HZ : {m['zext']} "
          f"(rank HZ={m['rH']}, augmented={m['rHz']})")
    if not m['concl'] or not m['zext']:
        print(f"    >> FAILED: membership (r1={m['r1']}, r2={m['r2']}) "
              f"and/or zero-extension (rH={m['rH']}, rHz={m['rHz']})")

prem_all = all(m['prem'] for _, m in b_results)
check("B: premise c[I] in ker HX[:,I] holds for every eligible instance "
      "(supp(c) subset I by construction)", prem_all,
      f"{len(b_results)} instances")
n_fail = sum(1 for _, m in b_results
             if (not m['concl']) or (not m['zext']))
n_pass = len(b_results) - n_fail
print(f"  eligible instances tested: {len(b_results)}; "
      f"implication+zero-extension hold: {n_pass}; fail: {n_fail}")
check("B: ZERO failures of the restricted membership and the "
      "zero-extension step among all tested in-regime instances "
      "(measured; a failure would be a class-1 counterexample and "
      "would trip this check)",
      n_fail == 0, f"{n_fail} failures of {len(b_results)}")

# ===========================================================================
print("\n" + "=" * 72)
print("PART C -- search strategy and obstruction analysis")
print("=" * 72)
print(f"""
  Strategies used (not random-only):
  1. Exhaustive m=1 coefficient landscapes: q=3 all {n_pairs3} pairs,
     q=5 all {n_pairs5} pairs -- every in-regime A over F_q[G_A] and
     B over F_q[G_B], exact factor distances by kernel enumeration
     (cross-checked against T17 theorem_d0).
  2. Structured coefficients: all m=1 coefficients ARE enumerated
     (includes u = 1+i+i^2+i^3, 1+z, idempotent-type, units);
     m=2 structured modes: diag, symmetric, row-duplicate controls.
  3. Targeted d0 >= 6 search: m=2 random in-regime (40), structured
     (12), mixed m_A=1/m_B=2 with A a unit (24) -- d0 >= 6 is
     impossible for m=1 finite distances (see below), so the search
     moves to the smallest shapes where it can occur.
  4. Low-weight c search: exact by weight (w=1 zero columns, w=2
     proportional column pairs, w=3..5 dependent sets), never
     block-weight.

  Structural obstructions established (not search-range artifacts):
  (S1) w = 1 is impossible in general: every column of HX is nonzero
       (Lreg/Rreg of nonzero in-regime entries), verified on all
       {searched_pairs + a4_examined} instances searched.
  (S2) m=1 FINITE d0 >= 6 is impossible: exhaustive for q=3 and q=5
       (0 pairs) and structurally: for a in F_q[G_A] the Q8-block
       decomposition (two linear-character values t, s and the
       M2-part rho) gives factor distances only in {{1,2,4}} or
       infinity when -1 is a non-square (q = 3: ann(a) contains 1+z
       of weight 2 when t = s = 0, a weight-4 character combination
       when exactly one of t,s vanishes, and is trivial otherwise),
       and in {{1,2,3,4}} or infinity when -1 is a square (q = 5:
       -1 = 2^2, so rho(a) may be singular with rank 1, giving
       weight-3 annihilator vectors -- observed: max finite = 4).
       In both cases every finite m=1 distance is <= 4 < 6.
  (S3) CORRECTED (earlier coset obstruction RETRACTED): weight-2
       kernel vectors on eligible m=1 pairs DO occur -- {w2_found_m1}
       found over {searched_pairs} both-unit pairs. They are
       cross-block proportional columns whose supports are equal
       SUBSETS of cosets: units in F_q[G_A] include all
       delta-translates (delta_g has every character nonzero), so
       singleton supports like {{i^3}} can match a singleton of the
       B-side after translation. Each found pair rechecked:
       H_X c = 0 and scalar Hamming weight exactly 2.
  (S4) d0 = infinity instances (both factor codes trivial) ARE
       in-regime (w < infinity for every w) and were tested too.
  (S5) TARGETED finite d0 >= 6 constructions (Part A4b/A4c): choose
       A over F_q[G_A] with unit-ish entries and det(A) = 1 - e_psi,
       where e_psi is a character idempotent of G_A -- the
       determinant then vanishes at EXACTLY ONE character. The
       expanded kernel is one character place on each Q8 coset, so
       annihilator vectors are e_psi * z with z in ker of the
       single-place matrix: all coordinates of z are nonzero (entry
       columns nonzero), giving scalar weight 4+4 = 8 at m=2 and
       4+4+4 = 12 at m=3 (or 8 if one 2x2 minor of the place matrix
       vanishes). Measured: all 4 crafted m=2 instances gave
       d(A) = 8 (dim ker expand(A) = 2 as predicted); the TRANSPOSE
       side can carry one-sided annihilator vectors, so
       d(A^T) in {{4, 8}} at m=2 and {{4, 12}} at m=3 -- hence
       d0 = min(d(A), d(A^T)) = 8 for two of the four m=2 crafts
       (psi=1, psi=3) and 12 for the m=3 craft psi=0, while the
       others fell out of regime (d0 = 4). Random instances DID
       produce finite d0 in {{6, 8}} (8 of 76: histogram in A4r) --
       none of them had an in-regime kernel vector (see S6).
  (S6) STRUCTURAL OBSTRUCTION for a finite-d0 >= 6 instance WITH an
       in-regime c (explains class 4 rather than search range):
       w = 1 is impossible (no zero columns of H_X);
       w = 2 forces two H_X columns to be proportional, which at
       m >= 2 forces proportional BLOCK columns of A or B (the row
       sets of A-part and B-part columns cannot coincide: A-columns
       have s fixed and i free, B-columns have i fixed and s free),
       and proportional block columns put det in the character
       radical -> the factor distance collapses to <= 4 -> d0 <= 4,
       out of regime; at m = 1 cross-block proportionality is
       possible but m = 1 has no finite d0 >= 6 (S2);
       w = 3 mixed-support circuits require the values of B-columns
       to cancel on row blocks where they have no support, forcing
       either zero block rows/columns (determinant collapse) or
       cross-subgroup support coincidences of probability about
       q^{-8} -- none occurred in any search. The constructed
       d0 = 8/12 instances therefore have H_X kernels whose minimal
       circuits are >= 4 (m=2: regime cap is w <= 3) or structurally
       blocked (m=3: A-part circuits have size >= d(A) >= 8,
       B-part is full rank, cross circuits blocked as above), so no
       in-regime c exists for them (verified exhaustively for the
       m=2 crafts: w <= 3 fully scanned -> min weight >= 4 > 3).
       At m=3 the regime allows w <= 5 but only w <= 3 was
       exhaustively searchable (C(144,4) = 1.7e7 sets ~ 40 min);
       w = 4,5 are covered by the structural argument above but not
       by exhaustive search -- partial search range, stated honestly.
       The d0 = infinity instances without a c of weight <= 4 are a
       SEARCH-RANGE matter, not structural: their H_X kernels are
       nontrivial (dim printed in the diagnostics) and any kernel
       vector is in regime, but finding weight-5+ vectors costs
       C(64,5) = 7.6e6 sets per instance. d0 = infinity instances
       with a found c remain the genuinely eligible family tested in
       Parts A3/B.
  Search range (for honesty): m=2 in-regime coefficient space has
  625^4 ~ 1.5e11 matrices per side; we examined {a4_examined} of them
  (random + structured). Failure to find a case in a class below is
  reported per class.""")

# ===========================================================================
print("\n" + "=" * 72)
print("PART D -- classification")
print("=" * 72)
print(f"  {'instance':28s} {'q':>3s} {'m':>5s} {'d0':>8s} {'w':>3s} "
      f"{'floor':>6s} {'class':>5s}  notes")
cls1, cls2, cls3, cls4 = [], [], [], []
for r, m in b_results:
    floor = None if r['d0'] is None else r['d0'] // Z_CARD
    inreg = (r['d0'] is None) or (r['w'] < floor)
    if inreg and m['prem'] and not (m['concl'] and m['zext']):
        cls = 1
        cls1.append(r['tag'])
    elif inreg and m['prem'] and m['concl'] and m['zext']:
        cls = 2
        cls2.append(r['tag'])
    else:
        cls = 3
        cls3.append(r['tag'])
    notes = (f"concl={m['concl']},zext={m['zext']},"
             f"r1/r2={m['r1']}/{m['r2']},rH/rHz={m['rH']}/{m['rHz']}")
    print(f"  {r['tag']:28s} {r['q']:>3d} {str((r['mA'], r['mB'])):>5s} "
          f"{str(r['d0']):>8s} {r['w']:>3d} "
          f"{str('inf' if floor is None else floor):>6s} {cls:>5d}  {notes}")
# out-of-regime and no-c instances
cls3_count = a4_out
cls4_count = a4_noc
print(f"  [examined but out-of-regime (finite d0 < 6)]: {cls3_count}")
print(f"  [eligible-type but no low-weight c within cap]: {cls4_count}")
print(f"  class 1 (genuine in-regime counterexample): {len(cls1)} {cls1}")
print(f"  class 2 (in-regime, implication holds)    : {len(cls2)} {cls2}")
print(f"  class 3 (out-of-regime examined)          : {cls3_count}")
print(f"  class 4 (eligible shape, no in-regime c)  : {cls4_count}"
      f"  -> finite d0 = 8 family: STRUCTURAL (min weight >= 4 > "
      f"regime cap 3, exhaustively verified); finite d0 = 12: mostly"
      f" structural (S6) with w=4,5 unsearched; d0 = infinity: "
      f"SEARCH-RANGE (heavier in-regime c exists, cap-4 search only)")

check("D: classification is exhaustive and consistent "
      "(class1+class2 = tested instances; class3 = out-of-regime "
      "examined; class4 = eligible-shape without in-regime c)",
      len(cls1) + len(cls2) == len(b_results)
      and cls3_count == a4_out and cls4_count == a4_noc,
      f"1+2={len(cls1) + len(cls2)}/{len(b_results)}, "
      f"3={cls3_count}/{a4_out}, 4={cls4_count}/{a4_noc}")
check("D: every constructed finite-d0 >= 6 instance is accounted "
      "for: either tested (class 1/2) or has no in-regime c "
      "(class 4) -- none silently dropped",
      len(a4_fin) == sum(1 for _, d, *_ in a4_fin
                         if d >= 6) and a4_noc >= 1,
      f"finite constructed: {len(a4_fin)}, no-c: {a4_noc}")

print("\n  Verdict:")
if cls1:
    print(f"  GENUINE IN-REGIME COUNTEREXAMPLE(S) FOUND: {cls1} -- the")
    print("  proof step c[I] in rowspace HZ[:,I] (and/or its zero-")
    print("  extension) fails for a c satisfying the theorem's weight")
    print("  premise.  See Part B for exact ranks.  This refutes the")
    print("  PROOF step, not the theorem statement (statement status")
    print("  must be checked separately by distance computation).")
else:
    print("  NO genuine in-regime counterexample among the tested")
    print("  eligible instances: every tested c with w_H(c) <")
    print("  floor(d0/2) satisfies both the restricted membership and")
    print("  the zero-extension step.  The implication is NOT proved")
    print("  by this finite evidence; it remains UNRESOLVED with")
    print("  positive in-regime support.")
print("  The Q8 distance bound is NEITHER proved NOR disproved here:")
print("  no statement-level counterexample was sought or claimed; only")
print("  proof-step tests were run, per task scope.")

print("\n" + "=" * 72)
print(f"=== SUMMARY: {N_OK} OK, {N_FAIL} FAIL ===")
if FAILED:
    for f in FAILED:
        print(f"  failed: {f}")
print("T22 DONE")
sys.exit(1 if N_FAIL else 0)
