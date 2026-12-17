#!/usr/bin/env python3
"""Task 12 — Physical Coordinate Alignment Audit (Q8 distance proof).
Exact arithmetic mod odd q. All claims reported by this script are
COMPUTATIONAL OBSERVATIONS supplementing the analytic deliverable.
"""
import sys, itertools
sys.path.insert(0, 'verification')
import numpy as np
from m2_component_hx import (q8_mul, q8_conj, ONE, MINUS1, I, Jg, Kg, MI, MJ, MK,
                             ELEMS, IDX)

q = 5
ok_all = True
def check(name, cond):
    global ok_all
    ok_all = ok_all and bool(cond)
    print(f"  [{'OK ' if cond else 'FAIL'}] {name}")

# ================= exact F_q linear algebra =================
def rref(M):
    M = np.array(M, dtype=np.int64) % q
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % q != 0:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        invv = pow(int(M[r, c]), q - 2, q)
        M[r] = (M[r] * invv) % q
        for i in range(rows):
            if i != r and M[i, c] % q != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % q
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return M, pivots

def rank(M):
    if M.size == 0:
        return 0
    _, p = rref(M)
    return len(p)

def nullspace(M):
    """exact null space basis (list of vectors) of M (rows x cols) over F_q"""
    M = np.array(M, dtype=np.int64) % q
    if M.size == 0:
        return [np.eye(M.shape[1] if M.ndim == 2 and M.shape[1] else 0, dtype=np.int64)] if False else []
    R, piv = rref(M)
    cols = M.shape[1]
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=np.int64)
        v[f] = 1
        for i, p in enumerate(piv):
            v[p] = (-R[i, f]) % q
        basis.append(v)
    return basis

def rowspace_contains(RS_rows, v):
    """is v in rowspace of RS_rows?"""
    if len(RS_rows) == 0:
        return np.all(v % q == 0)
    M = np.array(RS_rows, dtype=np.int64) % q
    v = np.array(v, dtype=np.int64) % q
    Aug = np.vstack([M, v[None, :]])
    r0 = rank(M); r1 = rank(Aug)
    return r0 == r1

# ================= Q8 group data =================
GA = [ONE, MINUS1, I, MI]          # <i>
GB = [ONE, MINUS1, Jg, MJ]         # <j>
T_A = [ONE, I]                     # transversal of H in G_A
T_B = [ONE, Jg]                    # transversal of H in G_B
HH = [ONE, MINUS1]                 # H = {1,-1}

# product form  g = t*u*eps  bijection T_A x T_B x H -> G
PROD = {}
for ti, t in enumerate(T_A):
    for ui, u in enumerate(T_B):
        for hi, e in enumerate(HH):
            g = q8_mul(q8_mul(t, u), e)
            assert g not in PROD
            PROD[g] = (ti, ui, hi)
assert len(PROD) == 8

# ================= matrices of Def 2.10 (m_A=m_B=n_A=n_B=1) =========
def Lreg(x):
    """left regular of x (coords over ELEMS, supported on given set), 8x8 over G"""
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(ELEMS):
        for gpi, gp in enumerate(ELEMS):
            M[gi, gpi] = x[IDX[q8_mul(g, q8_conj(gp))]]   # Def 2.3: L(a)_{g,h}=a_{g h^{-1}} % q
    return M

def Lreg_g(x, elems):
    """left regular over subgroup elems (4x4)"""
    M = np.zeros((len(elems), len(elems)), dtype=np.int64)
    for gi, g in enumerate(elems):
        for gpi, gp in enumerate(elems):
            M[gi, gpi] = x[IDX[q8_mul(g, q8_conj(gp))]]   # Def 2.3 % q
    return M

def Rreg_g(x, elems):
    M = np.zeros((len(elems), len(elems)), dtype=np.int64)
    for gi, g in enumerate(elems):
        for gpi, gp in enumerate(elems):
            M[gi, gpi] = x[IDX[q8_mul(q8_conj(gp), g)]] % q
    return M

def build_H(a, b):
    """a coords on G_A, b coords on G_B (length-8 vectors, supported there).
    H_X = [L(a)^T | -R(b)]  (8x16);  H_Z = [R(b)^T | L(a)]  (8x16).
    L/R are the FULL-G regular representations (zero-padded)."""
    La = Lreg(a); Rb = Lreg(b)  # Lreg uses L over full G; R(b) = ?
    # right regular of b over full G: R_{g,g'} = b_{g'^{-1} g}
    RbR = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(ELEMS):
        for gpi, gp in enumerate(ELEMS):
            RbR[gi, gpi] = b[IDX[q8_mul(q8_conj(gp), g)]] % q
    HX = np.hstack([La.T % q, (-RbR) % q])
    HZ = np.hstack([RbR.T % q, La % q])
    return HX, HZ

# ================= classical d0 =================
def d_classical(x, elems):
    """d(C) for 1x1 classical parity check x over subgroup elems (expanded via L)."""
    M = Lreg_g(x, elems)
    ns = nullspace(M)
    if len(ns) == 0:
        return 10**9  # zero code: d = infinity
    best = 10**9
    # enumerate all kernel vectors if dim small
    dim = len(ns)
    assert dim <= 6, "kernel too big"
    for coeffs in itertools.product(range(q), repeat=dim):
        if all(c == 0 for c in coeffs):
            continue
        v = np.zeros(len(elems), dtype=np.int64)
        for c, bvec in zip(coeffs, ns):
            v = (v + c * bvec) % q
        w = int(np.count_nonzero(v))
        best = min(best, w)
    return best

def d0_of(a, b):
    return min(d_classical(a, GA), d_classical(b, GB),
               d_classical(a, GA), d_classical(b, GB))  # A^T=A, B^T=B for 1x1

# ================= support / I sets =================
def block_pos(reg, ti, ui):
    """physical positions (m=1) of H-block (reg, t, u); reg in {0,1}"""
    return [reg * 8 + IDX[q8_mul(q8_mul(T_A[ti], T_B[ui]), e)] for e in HH]

def w_H(c):
    w = 0
    for reg in (0, 1):
        for ti in range(2):
            for ui in range(2):
                if any(c[p] % q != 0 for p in block_pos(reg, ti, ui)):
                    w += 1
    return w

def support_blocks(c):
    out = []
    for reg in (0, 1):
        for ti in range(2):
            for ui in range(2):
                if any(c[p] % q != 0 for p in block_pos(reg, ti, ui)):
                    out.append((reg, ti, ui))
    return out

def I_sets(c):
    """X-side proof sets: I_A from c^1 (reg1 blocks), I_B from c^2 (reg2 blocks)"""
    IA = set(); IB = set()
    for (reg, ti, ui) in support_blocks(c):
        if reg == 0: IA.add(ti)
        else: IB.add(ui)
    return IA, IB

def I_scalar(IA, IB):
    """scalarized column set I-hat subset of [16]"""
    pos = set()
    for ti in IA:
        for ui in range(2):
            pos.update(block_pos(0, ti, ui))
    for ui in IB:
        for ti in range(2):
            pos.update(block_pos(1, ti, ui))
    return sorted(pos)

# ================= the LP-built reduced Z (row-restricted reading) ===
def extract_blocks_HX(a, b):
    """sharp-A (2x2 over F_q[H]-coords) from L_{G_A}(a)^T blocks,
       B-sharp (2x2 over F_q[H]-coords) from R_{G_B}(b) blocks.
    Returns arrays A_sh[2,2,2], B_sh[2,2,2] (last axis: coords of H = (1,-1))."""
    A_sh = np.zeros((2, 2, 2), dtype=np.int64)
    # sharp-A[(C),(C')] = F_q[H]-element x with L_H(x) = block of L_{G_A}(a)^T
    La = Lreg_g(a, GA)
    # order GA as (t, eps): t in T_A, eps in H : index = ti*2+hi
    def ga_idx(ti, hi):
        return GA.index(q8_mul(T_A[ti], HH[hi]))
    for ti in range(2):
        for tp in range(2):
            # block rows {ti}xH, cols {tp}xH of La^T
            blk = np.zeros((2, 2), dtype=np.int64)
            for hi in range(2):
                for hp in range(2):
                    blk[hi, hp] = La[ga_idx(tp, hp), ga_idx(ti, hi)]  # (La^T) rows (ti,hi) cols (tp,hp)
            # consistency: blk[hi,hp] should depend only on eps_hi*eps_hp^{-1}
            # s=1: (1,1) and (z,z); s=z: (1,z),(z,1)
            c1 = blk[0, 0]; c1b = blk[1, 1]
            cz = blk[0, 1]; czb = blk[1, 0]
            if not (c1 == c1b and cz == czb):
                raise AssertionError("H-block of sharp-A not F_q[H]-valued")
            A_sh[ti, tp, 0] = c1
            A_sh[ti, tp, 1] = cz
    B_sh = np.zeros((2, 2, 2), dtype=np.int64)
    Rb = Rreg_g(b, GB)
    def gb_idx(ui, hi):
        return GB.index(q8_mul(T_B[ui], HH[hi]))
    for ui in range(2):
        for up in range(2):
            blk = np.zeros((2, 2), dtype=np.int64)
            for hi in range(2):
                for hp in range(2):
                    blk[hi, hp] = Rb[gb_idx(ui, hi), gb_idx(up, hp)]
            # R-block: entry (eps_hi, eps_up) = y_{eps_hp^{-1} eps_hi} -> depends on eps_hi*eps_hp^{-1}
            c1 = blk[0, 0]; c1b = blk[1, 1]
            cz = blk[0, 1]; czb = blk[1, 0]
            if not (c1 == c1b and cz == czb):
                raise AssertionError("H-block of B-sharp not F_q[H]-valued")
            B_sh[ui, up, 0] = c1
            B_sh[ui, up, 1] = cz
    return A_sh, B_sh

def build_Z_LP(IA, IB, A_sh, B_sh):
    """LP-built reduced H_Z (proof's display, row-restricted reading), as rows x |I|.
    F_q[H]-level columns then scalarized:
      reg1 cols: (t in IA) x (u in [2]) x eps   [ |IA|*2*2 scalar cols ]
      reg2 cols: (t in [2]) x (u in IB) x eps
    rows: reg1 rows: (a in IA, b in IB);  reg2 rows: (a in IA, b in IB)
    entries: reg1: delta_{a,a'} * B_sh[b, (u), h-part of col? ...]
    Scalarized with the physical column ordering of I_scalar(IA,IB)."""
    # column label list matching I_scalar ordering
    cols = I_scalar(IA, IB)
    col_index = {p: k for k, p in enumerate(cols)}
    IA_l = sorted(IA); IB_l = sorted(IB)
    rows = []
    # reg1 rows: (a in IA, b in IB): entry vs col (t in IA, u, eps):
    #   delta_{t, a} * (B_sh^T)[b, (u)]-H-part:  B_sh^T[b,(u)] is F_q[H]-elem with coords:
    #   value at eps-col: R_H form: block between row H-part and col H-part:
    #   (B_sh^T)_{b, u}[hp, h] = B_sh[u, b][h, hp]
    for a in IA_l:
        for bidx in IB_l:
            r = np.zeros(len(cols), dtype=np.int64)
            for ti in IA_l:
                for ui in range(2):
                    for hi in range(2):
                        p = 0 * 8 + IDX[q8_mul(q8_mul(T_A[ti], T_B[ui]), HH[hi])]
                        if p in col_index and ti == a:
                            # col H-part hp=hi; row H-part h=bidx's?? row has no H-part in this
                            # reading: rows are F_q[H]-module indices only; entry = (B_sh^T)[bidx, u]
                            # evaluated as full 2x2 H-block between row-H (free?) ——> in the
                            # row-restricted reading rows are (a,b) labels WITHOUT h; the F_q[H]
                            # action is on columns: entry = the H-coefficient of B_sh^T[bidx,u]
                            # matching col's eps: B_sh^T[b,u] = coords (c1,cz) meaning
                            # element c1 + cz*z : value at col eps: c1 if eps=1 else cz
                            v = B_sh[ui, bidx, 0] if HH[hi] == ONE else B_sh[ui, bidx, 1]
                            r[col_index[p]] = v
            rows.append(r)
    # reg2 rows: (a in IA, b in IB): entry: sharp-A^T[a, t] * delta_{b, u}
    for a in IA_l:
        for bidx in IB_l:
            r = np.zeros(len(cols), dtype=np.int64)
            for ti in range(2):
                for ui in IB_l:
                    for hi in range(2):
                        p = 1 * 8 + IDX[q8_mul(q8_mul(T_A[ti], T_B[ui]), HH[hi])]
                        if p in col_index and ui == bidx:
                            # (sharp-A)[t, a] as H-elem: value at col eps
                            v = A_sh[ti, a, 0] if HH[hi] == ONE else A_sh[ti, a, 1]
                            r[col_index[p]] = v
            rows.append(r)
    return np.array(rows, dtype=np.int64) % q, cols

# ================= kernel search =================
def kernel_c_with_blocks(HX, blocks):
    """all nonzero c in ker HX supported on the given blocks (as F_q-vectors on [16])"""
    supp = []
    for (reg, ti, ui) in blocks:
        supp.extend(block_pos(reg, ti, ui))
    supp = sorted(set(supp))
    sub = HX[:, supp]
    ns = nullspace(sub)
    out = []
    dim = len(ns)
    if dim == 0:
        return out
    assert dim <= 5
    for coeffs in itertools.product(range(q), repeat=dim):
        if all(c == 0 for c in coeffs):
            continue
        c = np.zeros(16, dtype=np.int64)
        for cc, bv in zip(coeffs, ns):
            for k, p in enumerate(supp):
                c[p] = (c[p] + cc * bv[k]) % q
        out.append(c)
    return out

def find_c(HX, max_blocks=3):
    """enumerate c in ker HX by block supports up to max_blocks (no early break:
    mixed-register supports at k=2,3 are essential for a non-degenerate LP-built Z)"""
    allblocks = [(reg, ti, ui) for reg in (0, 1) for ti in range(2) for ui in range(2)]
    found = []
    seen = set()
    for k in range(1, max_blocks + 1):
        for bs in itertools.combinations(allblocks, k):
            for c in kernel_c_with_blocks(HX, list(bs)):
                key = tuple(int(x) for x in c)
                if key in seen:
                    continue
                seen.add(key)
                found.append(c)
    return found

# ================= main Q8 instance =================
def vec_on(pairs):
    v = np.zeros(8, dtype=np.int64)
    for g, val in pairs:
        v[IDX[g]] = val % q
    return v

print("=" * 72)
print("PART A — physical coordinates & bijection")
print("=" * 72)
# bijection checks
check("product form g = t*u*eps is a bijection T_A x T_B x H -> G", len(PROD) == 8)
# position maps
def pos(reg, g): return reg * 8 + IDX[g]
check("pos: reg1 positions 0..7, reg2 8..15 partition [16]",
      sorted([pos(r, g) for r in (0, 1) for g in ELEMS]) == list(range(16)))
# block = fiber over (reg, ti, ui): 2 positions, disjoint, cover
allp = []
for reg in (0, 1):
    for ti in range(2):
        for ui in range(2):
            allp.extend(block_pos(reg, ti, ui))
check("8 H-blocks x 2 positions = 16, disjoint", sorted(allp) == list(range(16)) and len(set(allp)) == 16)
# F_q[H]-col <-> physical: reg1 col label (t,u,eps) -> pos
check("reg1 F_q[H]-col (t,u,eps) -> physical pos bijective",
      len({block_pos(0, ti, ui)[hi] for ti in range(2) for ui in range(2) for hi in range(2)}) == 8)

print()
print("=" * 72)
print("PART B/D — Q8 instance, zero-extension implication")
print("=" * 72)
# instance: a = 1 + z on G_A ; b = 1 + z on G_B   (d0 = 2)
a = vec_on([(ONE, 1), (MINUS1, 1)])
b = vec_on([(ONE, 1), (MINUS1, 1)])
HX, HZ = build_H(a, b)
check("CSS: H_X H_Z^T = 0 (Prop 2.9)", np.all((HX @ HZ.T) % q == 0))
d0 = d0_of(a, b)
print(f"  d0 = {d0}; floor(d0/2) = {d0 // 2}")
check("rank H_X + rank H_Z <= 16 (K>=0)", rank(HX) + rank(HZ) <= 16)

A_sh, B_sh = extract_blocks_HX(a, b)

def test_direction(c, HX, HZ, label):
    """test zero-extension implication for c in ker(HX) w.r.t. rowspace(HZ)"""
    w = w_H(c)
    IA, IB = I_sets(c)
    Ihat = I_scalar(IA, IB)
    # premise P (physical restriction): c[I] in rowspace(HZ[:,I])
    HZ_I = HZ[:, Ihat]
    cI = c[Ihat]
    premP = rowspace_contains(list(HZ_I), cI)
    # premise L (LP-built, row-restricted reading)
    Zb, cols = build_Z_LP(IA, IB, A_sh, B_sh)
    assert cols == Ihat, "column ordering mismatch"
    premL = rowspace_contains(list(Zb), cI)
    # conclusion: c in rowspace(HZ)
    concl = rowspace_contains(list(HZ), c)
    # ext(rowspace(HZ[:,I])) subset rowspace(HZ)?  (validity for all vectors on I)
    ext_fail = None
    for r in HZ_I.T:  # columns of HZ_I = generators? rows of HZ_I are rows; ext each ROW
        pass
    # extend each ROW of HZ_I by zeros
    ext_ok = True
    witness = None
    for row in HZ_I:
        ext = np.zeros(16, dtype=np.int64)
        ext[Ihat] = row
        if not rowspace_contains(list(HZ), ext):
            ext_ok = False
            witness = ext
            break
    print(f"  {label}: w_H={w} wt={int(np.count_nonzero(c))} IA={sorted(IA)} IB={sorted(IB)} |I|={len(Ihat)}")
    print(f"      premise(P: physical HZ[:,I]) = {premP} | premise(L: LP-built) = {premL} | conclusion c in rowspace(HZ) = {concl}")
    print(f"      ext(rowspace HZ[:,I]) subset rowspace(HZ) : {ext_ok}" + ("" if ext_ok else "  <-- FAILS (witness found)"))
    return dict(w=w, IA=IA, IB=IB, Ihat=Ihat, premP=premP, premL=premL, concl=concl,
                ext_ok=ext_ok, witness=witness, c=c)

# enumerate kernel vectors with small block support
cands = find_c(HX, max_blocks=3)
print(f"  ker H_X vectors with <=3 block support: {len(cands)}")
results = []
for c in cands[:120]:
    results.append(test_direction(c, HX, HZ, "c in ker H_X"))

# search for a proof-step counterexample: premise true, conclusion false
print()
print("  -- counterexample search (premise TRUE, conclusion FALSE) --")
found_P = [r for r in results if r["premP"] and not r["concl"]]
found_L = [r for r in results if r["premL"] and not r["concl"]]
print(f"  count(premP & !concl) = {len(found_P)};  count(premL & !concl) = {len(found_L)}")

# structural comparison LP-built vs physical restriction on one example
print()
print("  -- structural comparison (first kernel vector) --")
c0 = results[0]["c"]
IA, IB = I_sets(c0)
Ihat = I_scalar(IA, IB)
HZ_I = HZ[:, Ihat]
Zb, cols = build_Z_LP(IA, IB, A_sh, B_sh)
print(f"  physical HZ[:,I]: shape {HZ_I.shape}, rank {rank(HZ_I)}")
print(f"  LP-built Z[I]   : shape {Zb.shape}, rank {rank(Zb)}")
check("LP-built == physical restriction", np.array_equal(Zb, HZ_I))
check("same rank (necessary for row-op relation)", rank(Zb) == rank(HZ_I))
# rowspace equality?
if rank(Zb) == rank(HZ_I):
    same_rs = all(rowspace_contains(list(Zb), r) for r in HZ_I) and \
              all(rowspace_contains(list(HZ_I), r) for r in Zb)
else:
    same_rs = False
check("same rowspace (necessary for row operations)", same_rs)

# which rows of HZ are good (supported on I)?
print()
print("  -- good/bad row analysis of HZ w.r.t. I --")
good = 0; bad = 0
for row in HZ:
    supp_out = [k for k in range(16) if row[k] % q != 0 and k not in Ihat]
    if not supp_out: good += 1
    else: bad += 1
print(f"  rows of HZ supported entirely on I (good): {good}; rows with support outside I (bad): {bad}")
check("some row of HZ not supported on I (S1 fails for proper I)", bad > 0)

# N&S condition check: ext(rowspace(HZ[:,I])) ⊆ rowspace(HZ)  (all-c validity)
ext_all = True
for row in HZ_I:
    ext = np.zeros(16, dtype=np.int64); ext[Ihat] = row
    if not rowspace_contains(list(HZ), ext):
        ext_all = False
check("N&S-all condition ext(rowspace HZ[:,I]) ⊆ rowspace(HZ)", ext_all)

print()
print("  -- variant sweep over (a,b): search premise TRUE & conclusion FALSE --")
variants = []
def mk(pairsA, pairsB):
    return vec_on(pairsA), vec_on(pairsB)
var_list = [
    ([(ONE,1),(MINUS1,1)], [(ONE,1),(MINUS1,1)]),
    ([(ONE,1),(MINUS1,1)], [(ONE,1),(Jg,1)]),
    ([(ONE,1),(I,1)],      [(ONE,1),(MINUS1,1)]),
    ([(ONE,1),(I,1)],      [(ONE,1),(Jg,1)]),
    ([(ONE,1),(I,1),(MINUS1,1),(MI,1)], [(ONE,1),(Jg,1)]),
    ([(ONE,1),(MINUS1,1),(I,1),(MI,1)], [(ONE,1),(MINUS1,1),(Jg,1),(MJ,1)]),
]
for va, vb in var_list:
    a2 = vec_on(va); b2 = vec_on(vb)
    HX2, HZ2 = build_H(a2, b2)
    if not np.all((HX2 @ HZ2.T) % q == 0):
        print("  variant CSS fail"); continue
    d02 = d0_of(a2, b2)
    try:
        As2, Bs2 = extract_blocks_HX(a2, b2)
    except AssertionError:
        print("  variant block-extract fail"); continue
    cs = find_c(HX2, max_blocks=3)
    nP = nL = nBoth = 0
    wit = None
    for c in cs[:150]:
        IA, IB = I_sets(c)
        Ihat = I_scalar(IA, IB)
        premP = rowspace_contains(list(HZ2[:, Ihat]), c[Ihat])
        Zb, cols = build_Z_LP(IA, IB, As2, Bs2)
        premL = rowspace_contains(list(Zb), c[Ihat]) if Zb.size else False
        concl = rowspace_contains(list(HZ2), c)
        if premP: nP += 1
        if premL: nL += 1
        if (premP or premL) and not concl:
            nBoth += 1
            if wit is None:
                wit = (c, IA, IB, Ihat, premP, premL, concl, d02, HX2, HZ2, As2, Bs2)
    print(f"  variant a={va} b={vb}: d0={d02} #c={len(cs)} premP={nP} premL={nL} (prem & !concl)={nBoth}")
    variants.append(wit)
wits = [w for w in variants if w is not None]
if wits:
    c, IA, IB, Ihat, premP, premL, concl, d02, HX2, HZ2, As2, Bs2 = wits[0]
    print()
    print("  FOUND proof-step counterexample:")
    print(f"    d0={d02}, floor(d0/2)={d02//2}, wt(c)={int(np.count_nonzero(c))}, w_H={w_H(c)}, IA={sorted(IA)}, IB={sorted(IB)}, |I|={len(Ihat)}")
    print(f"    premise(P)={premP} premise(L)={premL} conclusion={concl}")
    print(f"    wt(c) < floor(d0/2) (bound counterexample)? {int(np.count_nonzero(c)) < d02 // 2}")
    # dump the witness data for the report
    np.save('/tmp/wit_c.npy', c); np.save('/tmp/wit_Ihat.npy', np.array(Ihat))
    np.save('/tmp/wit_HZ.npy', HZ2); np.save('/tmp/wit_HZI.npy', HZ2[:, Ihat])
    print(f"    HZ shape {HZ2.shape}; HZ[:,I] shape {HZ2[:, Ihat].shape}, rank {rank(HZ2[:, Ihat])}")

print()
print("=" * 72)
print("PART D — bound distinction")
print("=" * 72)
if found_P:
    r = found_P[0]
    print(f"  proof-step counterexample: c (wt={int(np.count_nonzero(r['c']))}, w_H={r['w']})")
    print(f"  d0={d0}, floor(d0/2)={d0//2}:  wt(c) < floor(d0/2)? {int(np.count_nonzero(r['c'])) < d0 // 2}")
    print(f"  => counterexample to the BOUND? {int(np.count_nonzero(r['c'])) < d0 // 2}")
else:
    print("  no (premP & !concl) found in <=2-block search")

# register-pure lemma check: for every c in ker HX found, d0 <= 2*w_H
print()
print("  -- lemma check: d0 <= 2*w_H(c) for all found nonzero c in ker H_X --")
lemma_ok = all(d0 <= 2 * r["w"] for r in results)
check("d0 <= 2*w_H(c) on all found c", lemma_ok)

print()
print("=" * 72)
print("PART B(2) — symmetric direction: c in ker H_Z")
print("=" * 72)
candsZ = find_c(HZ, max_blocks=2)
print(f"  ker H_Z vectors with <=2 block support: {len(candsZ)}")
resZ = []
for c in candsZ[:40]:
    # Z-side sets: I^Z_B from c's reg1 blocks (B-factor on reg1), I^Z_A from c's reg2 blocks
    IZ_A = set(); IZ_B = set()
    for (reg, ti, ui) in support_blocks(c):
        if reg == 0: IZ_B.add(ui)   # reg1 restricted factor is (s,u)
        else: IZ_A.add(ti)          # reg2 restricted factor is (i,t)
    # scalar set
    pos_set = set()
    for ui in IZ_B:
        for ti in range(2):
            pos_set.update(block_pos(0, ti, ui))
    for ti in IZ_A:
        for ui in range(2):
            pos_set.update(block_pos(1, ti, ui))
    IhatZ = sorted(pos_set)
    premP = rowspace_contains(list(HX[:, IhatZ]), c[IhatZ])
    concl = rowspace_contains(list(HX), c)
    resZ.append((int(np.count_nonzero(c)), w_H(c), premP, concl))
    print(f"  c in ker H_Z: wt={resZ[-1][0]} w_H={resZ[-1][1]} premise(HX[:,I])={premP} conclusion(c in rowspace HX)={concl}")
found_Z = [t for t in resZ if t[2] and not t[3]]
print(f"  count(premP & !concl) in Z-direction: {len(found_Z)}")

print()
print("=" * 72)
print("PART E — dihedral instance D_4 = <r,s | r^4=s^2=1, srs=r^-1>")
print("=" * 72)
# elements: (w, x): r^w s^x
def dm(a1):
    (w1, x1), (w2, x2) = a1
    return ((w1 + ((-1) ** x1) * w2) % 4, (x1 + x2) % 2)
D = [(w, x) for w in range(4) for x in range(2)]
def dmul(g, h): return dm((g, h))
def dconj_inv(g):  # inverse
    (w, x) = g
    if x == 0: return ((-w) % 4, 0)
    else: return (w, 1)   # reflections are self-inverse: (w s)^2 = w s w s = w (s w s) = w w^{-1} = 1
def d_idx(g): return D.index(g)
# G_A = <r> = {(w,0)}; G_B = <s> = {(0,0),(0,1)}; H = {1}
GA_D = [(w, 0) for w in range(4)]
GB_D = [(0, 0), (0, 1)]
def Lreg_D(x, elems_rows, elems_cols):
    M = np.zeros((len(elems_rows), len(elems_cols)), dtype=np.int64)
    for gi, g in enumerate(elems_rows):
        for gpi, gp in enumerate(elems_cols):
            # L_{g,g'} = x_{g^{-1} g'}
            s = dmul(g, dconj_inv(gp))   # Def 2.3: L(a)_{g,h}=a_{g h^{-1}}
            M[gi, gpi] = x[d_idx(s)]
    return M
def Rreg_D(x, elems_rows, elems_cols):
    M = np.zeros((len(elems_rows), len(elems_cols)), dtype=np.int64)
    for gi, g in enumerate(elems_rows):
        for gpi, gp in enumerate(elems_cols):
            s = dmul(dconj_inv(gp), g)
            M[gi, gpi] = x[d_idx(s)]
    return M
def build_H_D(a, b):
    # a coords on D (supported GA_D), b on D (supported GB_D)
    La = Lreg_D(a, D, D)
    Rb = Rreg_D(b, D, D)
    HX = np.hstack([La.T % q, (-Rb) % q])
    HZ = np.hstack([Rb.T % q, La % q])
    return HX, HZ
aD = np.zeros(8, dtype=np.int64); aD[d_idx((0, 0))] = 1; aD[d_idx((2, 0))] = 1  # a = 1 + r^2
bD = np.zeros(8, dtype=np.int64); bD[d_idx((0, 0))] = 1; bD[d_idx((0, 1))] = 1  # b = 1 + s
HXD, HZD = build_H_D(aD, bD)
check("D4 CSS: H_X H_Z^T = 0", np.all((HXD @ HZD.T) % q == 0))
# blocks for D4: H trivial => blocks are single positions; product form g = t*u with t in GA_D, u in GB_D
PROD_D = {}
for t in GA_D:
    for u in GB_D:
        g = dmul(t, u)
        PROD_D[g] = (t, u)
check("D4 product form GA_D x GB_D -> D bijective", len(PROD_D) == 8)
def posD(g): return d_idx(g)          # reg1
def posD2(g): return 8 + d_idx(g)     # reg2
def blockD(reg, g):
    # H trivial: block = single position of g in reg
    return [reg * 8 + d_idx(g)]
def wHD(c):
    w = 0
    for reg in (0, 1):
        for g in D:
            if c[reg * 8 + d_idx(g)] % q != 0: w += 1
    return w
def supportD(c):
    out = []
    for reg in (0, 1):
        for g in D:
            if c[reg * 8 + d_idx(g)] % q != 0: out.append((reg, g))
    return out
def IsetsD(c):
    # X-side: reg1 -> t-part (IA subset GA_D); reg2 -> u-part (IB subset GB_D)
    IA = set(); IB = set()
    for (reg, g) in supportD(c):
        t, u = PROD_D[g]
        if reg == 0: IA.add(t)
        else: IB.add(u)
    return IA, IB
def IhatD(IA, IB):
    ps = set()
    for t in IA:
        for u in GB_D: ps.add(d_idx(dmul(t, u)))
    for u in IB:
        for t in GA_D: ps.add(8 + d_idx(dmul(t, u)))
    return sorted(ps)
# d0 for D4 instance: classical codes over G_A (len 4), G_B (len 2)
def d_class_D(x, elems):
    M = Lreg_D(x, elems, elems)
    ns = nullspace(M)
    if not ns: return 10**9
    best = 10**9
    for coeffs in itertools.product(range(q), repeat=len(ns)):
        if all(cc == 0 for cc in coeffs): continue
        v = np.zeros(len(elems), dtype=np.int64)
        for cc, bv in zip(coeffs, ns): v = (v + cc * bv) % q
        best = min(best, int(np.count_nonzero(v)))
    return best
d0D = min(d_class_D(aD, GA_D), d_class_D(bD, GB_D))
print(f"  d0(D4 instance) = {d0D}; floor(d0/2) = {d0D // 2}")
# kernel search D4
def find_cD(HX, maxk=3):
    blocks = [(reg, g) for reg in (0, 1) for g in D]
    found = []
    for k in range(1, maxk + 1):
        for bs in itertools.combinations(blocks, k):
            supp = sorted(set(p for (reg, g) in bs for p in blockD(reg, g)))
            ns = nullspace(HX[:, supp])
            if not ns: continue
            assert len(ns) <= 5
            for coeffs in itertools.product(range(q), repeat=len(ns)):
                if all(cc == 0 for cc in coeffs): continue
                c = np.zeros(16, dtype=np.int64)
                for cc, bv in zip(coeffs, ns):
                    for kk, p in enumerate(supp): c[p] = (c[p] + cc * bv[kk]) % q
                found.append(c)
        if found: break
    return found
candsD = find_cD(HXD, 2)
print(f"  ker H_X(D4) vectors with <=2 support: {len(candsD)}")
resD = []
for c in candsD[:40]:
    IA, IB = IsetsD(c)
    Ihat = IhatD(IA, IB)
    premP = rowspace_contains(list(HZD[:, Ihat]), c[Ihat])
    concl = rowspace_contains(list(HZD), c)
    ext_ok = True; wit = None
    for row in HZD[:, Ihat]:
        ext = np.zeros(16, dtype=np.int64); ext[Ihat] = row
        if not rowspace_contains(list(HZD), ext):
            ext_ok = False; wit = ext; break
    resD.append((int(np.count_nonzero(c)), wHD(c), premP, concl, ext_ok))
    print(f"  c: wt={resD[-1][0]} w_H={resD[-1][1]} IA={sorted(IA,key=str)} IB={sorted(IB,key=str)}"
          f" premise={premP} concl={concl} ext_all={ext_ok}")
found_D = [t for t in resD if t[2] and not t[3]]
print(f"  count(premP & !concl) D4: {len(found_D)}; count(!ext_all): {sum(1 for t in resD if not t[4])}")

# register-pure lemma on D4: d0 <= w_H(c) for register-pure c (H trivial: 2*w -> w? check both)
print()
print("  -- lemma check D4: d0 <= 2*w_H(c) for all found c --")
check("D4: d0 <= 2 w_H(c)", all(d0D <= 2 * t[1] for t in resD))

print()
print("=" * 72)
print("OVERALL:", "ALL CHECKS PASSED" if ok_all else "SOME CHECKS FAILED")
print("=" * 72)
sys.exit(0 if ok_all else 1)
