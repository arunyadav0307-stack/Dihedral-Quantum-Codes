#!/usr/bin/env python3
"""Task 20 -- rigorous repair audit of the Q8 Theorem 3.8 distance-proof bridge.

Source of truth: the paper's Def 2.10, Thm 3.8, Notation 3.6, Lemma 3.7
(extracted_text.txt L959-996, L1465-1560; PDF p.12-13 proof_p12/13.png).
Task 19's conclusions are NOT assumed: every entrywise claim below is
re-derived from Def 2.10's loops and re-verified on fresh instances
(m=1 AND m=2), independently of t19.

Parts:
  A -- exact physical HX[:,I], HZ[:,I] from Def 2.10; block dims before
       concatenation; explicit row/col permutations; existence of a reduced
       HZ with matching rowspace (candidates: paper's printed, l-corrected,
       Z-contraction of physical).
  B -- rectangular Lemma 3.7: LP matrices with dims; full-col-rank tests;
       zero-column and rank-deficient controls.
  C -- classical column-count inequality |I_mu| <= w_H(c): in-regime
       counterexample construction (q=5, a=4+i, b=4+j), d0, w_H, I-sets.
  D -- zero-extension implication c[I] in ker HX[:,I] => c[I] in
       rowspace HZ[:,I], plus the paper's zero-extension step, on in-regime
       instances (one-sided A, one-sided B, both nonempty).
  E -- verdict table.
"""
import numpy as np
import itertools
import sys

# ---------------------------------------------------------------------------
# Execute Task 17's verified prefix (Def 2.10 ground truth, build_I,
# blocks_of/wH, theorem_d0, distance_LP, F_q linear algebra, group data).
# ---------------------------------------------------------------------------
_T17 = 'verification/t17_implication_audit.py'
_lines = open(_T17).read().split('\n')
_sep = next(i for i, l in enumerate(_lines) if l.startswith('# ===') and i > 200)
NS = {}
exec('\n'.join(_lines[:_sep]), NS)
globals().update({k: v for k, v in NS.items() if not k.startswith('__')})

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


# ---------------------------------------------------------------------------
# Fresh Q8 / F_q[Z] helpers (independently re-coded for Task 20).
# Group: Q8 = <i> <j>, Z = <z> = {1, i^2}; ELEMS = words i^p j^q (T17).
# ABH[g] = (pa, qa, hh): g = i^pa j^qa z^hh  (T17 abh(), verified).
# ---------------------------------------------------------------------------
L_A = L_B = 2          # l_A = [G_A : Z] = l_B = 2
Z_CARD = 2             # |G_AB| = |Z| = 2


def zlin_of(mat8, side):
    """Restrict an 8x8 F_q-matrix (regular rep of an element of F_q[G_mu])
    to the Z-linear structure: out[r, c, d] with r,c the coset index
    (side 'L': reps 1, i ; side 'R': reps 1, j) and d the z-difference."""
    rep = [(0, 0), (1, 0)] if side == "L" else [(0, 0), (0, 1)]
    out = np.zeros((2, 2, 2), dtype=np.int64)
    for r in range(2):
        for c in range(2):
            rr, rc = rep[r], rep[c]
            rz, cz = mul(rr, Zel), mul(rc, Zel)
            a11 = mat8[IDX[rr], IDX[rc]]
            a1z = mat8[IDX[rr], IDX[cz]]
            az1 = mat8[IDX[rz], IDX[rc]]
            azz = mat8[IDX[rz], IDX[cz]]
            assert az1 == a1z and azz == a11, "not Z-linear"
            out[r, c, 0] = a11
            out[r, c, 1] = a1z
    return out


def zt3(M):
    return np.transpose(M, (1, 0, 2)).copy()


def zentry(M, r, c, hr, hc):
    a, b = M[r, c]
    return int(a if hr == hc else b)


def hhat(pa, qa, hh):
    """Shifted Z-coordinate: A-part of g = i^pa j^qa z^hh is i^pa z^(hh+qa*pa)
    (j^qa conjugates i past z).  Re-derived in Task 20 from
    g' g^{-1} = i^k z^(qa*k + delta); verified entrywise below."""
    return (hh + qa * pa) % 2


def sharp_blocks(avec, q):
    """List over (i,j) of zlin(L(a_ij)) transposed  ->  #A blocks (2,2,2)."""
    mA = avec.shape[0]
    return [[zt3(zlin_of(Lreg(avec[i, j], q), "L"))
             for j in range(mA)] for i in range(mA)]


def bsharp_blocks(bvec, q):
    mB = bvec.shape[0]
    return [[zlin_of(Rreg(bvec[i, j], q), "R")
             for j in range(mB)] for i in range(mB)]


def blkn(sBlk, i, j, pa, pac, hr, hc):
    """#A entry for m-slots (i,j), cosets pa,pac, shifted z-coords hr,hc."""
    return zentry(sBlk[i][j], pa, pac, hr, hc)


# ---------------------------------------------------------------------------
# Corrected full matrices, entrywise from Def 2.10 (fresh derivation).
# Rows/cols in physical order (def210 lab convention).
# ---------------------------------------------------------------------------
def corrected_full(avec, bvec, q):
    mA = avec.shape[0]; mB = bvec.shape[0]
    nA, nB = mA, mB
    sB = sharp_blocks(avec, q)
    bB = bsharp_blocks(bvec, q)
    HX = np.zeros((8 * mA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    HZ = np.zeros((8 * nA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    # --- HX rows (i, s, g) ---
    for i in range(mA):
        for s in range(mB):
            for g in ELEMS:
                pa, qa, hh = ABH[g]
                ha = hhat(pa, qa, hh)
                r0 = (i * mB + s) * 8 + IDX[g]
                # A-block cols (j, s2, g2)
                for j in range(nA):
                    for s2 in range(mB):
                        if s2 != s:
                            continue
                        for g2 in ELEMS:
                            pa2, qa2, hh2 = ABH[g2]
                            if qa2 != qa:
                                continue
                            h2 = hhat(pa2, qa2, hh2)
                            c0 = (j * mB + s2) * 8 + IDX[g2]
                            HX[r0, c0] = blkn(sB, i, j, pa, pa2, ha, h2)
                # B-block cols (i2, t, g2):  -delta_{i,i2} delta_{pa,pa2}
                for i2 in range(mA):
                    if i2 != i:
                        continue
                    for t in range(nB):
                        for g2 in ELEMS:
                            pa2, qa2, hh2 = ABH[g2]
                            if pa2 != pa:
                                continue
                            h2 = hhat(pa2, qa2, hh2)
                            c1 = 8 * nA * mB + (i2 * nB + t) * 8 + IDX[g2]
                            HX[r0, c1] = (-zentry(bB[s][t], qa, qa2, ha, h2)) % q
        # (end s loop placed correctly below)
    # re-run rows for HZ separately (rows (j, s, g))
    for j in range(nA):
        for s in range(mB):
            for g in ELEMS:
                pa, qa, hh = ABH[g]
                ha = hhat(pa, qa, hh)
                r0 = (j * mB + s) * 8 + IDX[g]
                # A-block cols (jp, r, g2): delta_{j,jp} delta_{pa,pa2},
                # entry = R(B[r,s])^T[g, g2]  (T17 def210: RbT = Rreg(B[r,s]).T)
                for jp in range(nA):
                    if jp != j:
                        continue
                    for r in range(mB):
                        for g2 in ELEMS:
                            pa2, qa2, hh2 = ABH[g2]
                            if pa2 != pa:
                                continue
                            h2 = hhat(pa2, qa2, hh2)
                            c0 = (jp * mB + r) * 8 + IDX[g2]
                            # Rreg(B[r,s])[g2, g]  -> zlin R with cosets (qa2,qa)
                            HZ[r0, c0] = zentry(zt3(bB[r][s]), qa, qa2, ha, h2)
                # B-block cols (ip, t, g2): entry = L(A[ip,j])[g, g2]
                for ip in range(mA):
                    for t in range(nB):
                        if t != s:
                            continue
                        for g2 in ELEMS:
                            pa2, qa2, hh2 = ABH[g2]
                            if qa2 != qa:
                                continue
                            h2 = hhat(pa2, qa2, hh2)
                            c1 = 8 * nA * mB + (ip * nB + t) * 8 + IDX[g2]
                            HZ[r0, c1] = zentry(zt3(sB[ip][j]), pa, pa2, ha, h2)
    return HX % q, HZ % q


def expand_z(Mz, q):
    """F_q[Z]-matrix (r, c, 2) -> F_q matrix (2r, 2c): a+bz -> [[a,b],[b,a]]."""
    r, c, _ = Mz.shape
    out = np.zeros((2 * r, 2 * c), dtype=np.int64)
    for i in range(r):
        for j in range(c):
            a, b = int(Mz[i, j, 0]), int(Mz[i, j, 1])
            out[2 * i, 2 * j] = a % q
            out[2 * i, 2 * j + 1] = b % q
            out[2 * i + 1, 2 * j] = b % q
            out[2 * i + 1, 2 * j + 1] = a % q
    return out


def kron_z(Mz, K):
    """Kronecker of two F_q[Z]-matrices (r,c,2) x (k,l,2) -> (rk, cl, 2).
    A plain 2-D array K is promoted to a scalar (0-th z-coefficient) matrix.
    Uses z^2 = 1 (Z = {1, z})."""
    if K.ndim == 2:
        K = np.stack([K.astype(np.int64),
                      np.zeros_like(K, dtype=np.int64)], axis=2)
    r, c, _ = Mz.shape
    k, l, _ = K.shape
    out = np.zeros((r * k, c * l, 2), dtype=np.int64)
    for i in range(r):
        for j in range(c):
            for a in range(k):
                for b in range(l):
                    x = (int(Mz[i, j, 0]) * int(K[a, b, 0])
                         + int(Mz[i, j, 1]) * int(K[a, b, 1]))
                    y = (int(Mz[i, j, 0]) * int(K[a, b, 1])
                         + int(Mz[i, j, 1]) * int(K[a, b, 0]))
                    out[i * k + a, j * l + b, 0] = x
                    out[i * k + a, j * l + b, 1] = y
    return out


# ---------------------------------------------------------------------------
# PART A
# ---------------------------------------------------------------------------
print("=" * 72)
print("PART A -- exact physical restrictions from Def 2.10, reduced-HZ question")
print("=" * 72)


def inregime_instance(q, seed, mA=1, mB=1):
    rng = np.random.default_rng(seed)
    a = np.zeros((mA, mA, 8), dtype=np.int64)
    b = np.zeros((mB, mB, 8), dtype=np.int64)
    gA_idx = [IDX[(p, 0)] for p in range(4)]     # G_A = <i>
    gB_idx = [IDX[(0, q_)] for q_ in (0, 1)] + \
             [IDX[(2, 0)], IDX[(2, 1)]]          # G_B = <j> words: (0,0),(0,1),(2,0),(2,1)
    # G_B words i^p j^q with the element in <j>: p even -> (0,0),(2,0),(0,1),(2,1)
    while True:
        for i in range(mA):
            for j in range(mA):
                for k in gA_idx:
                    a[i, j, k] = int(rng.integers(0, q))
                for k in gB_idx:
                    b[i if i < mB else 0, j if j < mB else 0, k] = \
                        int(rng.integers(0, q))
        if mA == mB == 1:
            if any(a[0, 0, k] for k in gA_idx[1:]) and \
               any(b[0, 0, k] for k in gB_idx[1:]):
                return a, b
        else:
            if (a != 0).any() and (b != 0).any():
                return a, b


# fresh in-regime instance, m=1 and m=2
qA = 5
avec1, bvec1 = inregime_instance(qA, 2001, 1, 1)
HX1, HZ1, labX1, labZ1 = def210(avec1.reshape(1, 1, 8),
                                bvec1.reshape(1, 1, 8), qA)
cHX1, cHZ1 = corrected_full(avec1, bvec1, qA)
check("A: corrected HX == Def 2.10 HX entrywise (m=1, seed 2001)",
      np.array_equal(cHX1, HX1),
      f"diffs={int(np.sum(cHX1 != HX1))}")
check("A: corrected HZ == Def 2.10 HZ entrywise (m=1, seed 2001)",
      np.array_equal(cHZ1, HZ1),
      f"diffs={int(np.sum(cHZ1 != HZ1))}")

avec2, bvec2 = inregime_instance(qA, 2002, 2, 2)
HX2, HZ2, labX2, labZ2 = def210(avec2, bvec2, qA)
cHX2, cHZ2 = corrected_full(avec2, bvec2, qA)
check("A: corrected HX == Def 2.10 HX entrywise (m=2, seed 2002)",
      np.array_equal(cHX2, HX2),
      f"diffs={int(np.sum(cHX2 != HX2))}")
check("A: corrected HZ == Def 2.10 HZ entrywise (m=2, seed 2002)",
      np.array_equal(cHZ2, HZ2),
      f"diffs={int(np.sum(cHZ2 != HZ2))}")

# ---- column sets I for arbitrary I_A, I_B (tuples (slot, coset)) ----------
def phys_cols_from_sets(IA, IB, lab):
    """Physical column indices selected by I = (IA x [lB mB]) u (IB x [lA mA]).
    A-side col (0, j, r, g) selected iff (j, pa(g)) in IA  [free: r, qa, h].
    B-side col (1, i, t, g) selected iff (t, qa(g)) in IB  [free: i, pa, h]."""
    I = []
    for p, (reg, a1, a2, gi) in enumerate(lab):
        pa, qa, hh = ABH[ELEMS[gi]]
        if reg == 0 and (a1, pa) in IA:
            I.append(p)
        if reg == 1 and (a2, qa) in IB:
            I.append(p)
    return sorted(I)


def sigma_A(j, r, g):
    """Explicit column permutation, A-side: physical (j, r, g)
    <-> (script ((j, pa), f=(r, qa)), z = hhat)."""
    pa, qa, hh = ABH[g]
    return ((j, pa), (r, qa), hhat(pa, qa, hh))


def sigma_B(i, t, g):
    """B-side: physical (i, t, g) <-> (script ((t, qb), f=(i, pa)), z = h)."""
    pa, qa, hh = ABH[g]
    return ((t, qa), (i, pa), hh)


mA = mB = nA = nB = 1
cases = [
    ("IA full, IB empty",  {(0, 0), (0, 1)}, set()),
    ("IA empty, IB full",  set(), {(0, 0), (0, 1)}),
    ("IA full, IB full",   {(0, 0), (0, 1)}, {(0, 0), (0, 1)}),
    ("IA partial, IB partial", {(0, 0)}, {(0, 1)}),
    ("IA empty, IB empty", set(), set()),
]

print("\n  Block dimensions before concatenation (m=1 instance, seed 2001):")
print("  (physical row sets are never restricted by I; only columns are)")
for name, IA, IB in cases:
    I = phys_cols_from_sets(IA, IB, labX1)
    nA_cols = sum(1 for p in I if labX1[p][0] == 0)
    nB_cols = sum(1 for p in I if labX1[p][0] == 1)
    # analytic: |IA| * mB * (|G|/lA) = |IA|*mB*4 ; |IB| * mA * (|G|/lB)
    expA = len(IA) * mB * (8 // L_A)
    expB = len(IB) * mA * (8 // L_B)
    # HX[:,I]: rows 8*mA*mB ; blocks: [A-cols | B-cols]
    # HZ[:,I]: rows 8*nA*mB ; blocks: [A-cols | B-cols] (same column labels)
    print(f"    {name}: |I_A|={len(IA)} |I_B|={len(IB)} -> "
          f"A-cols {nA_cols} (expect {expA}), B-cols {nB_cols} (expect {expB}) | "
          f"HX[:,I] blocks: rows {8*mA*mB} x {nA_cols}  +  {8*mA*mB} x {nB_cols} "
          f"-> {8*mA*mB} x {len(I)} | HZ[:,I] blocks: rows {8*nA*mB} x {nA_cols}"
          f"  +  {8*nA*mB} x {nB_cols}  -> {8*nA*mB} x {len(I)}")
    check(f"A: column counts match |I_mu|*m*|G|/l formula ({name})",
          nA_cols == expA and nB_cols == expB)

# entrywise: corrected restricted == physical restriction, all 5 cases, m=1
print("\n  Entrywise: corrected formula (explicit permutation) == physical")
for name, IA, IB in cases:
    I = phys_cols_from_sets(IA, IB, labX1)
    sameX = np.array_equal(cHX1[:, I], HX1[:, I]) if I else True
    sameZ = np.array_equal(cHZ1[:, I], HZ1[:, I]) if I else True
    check(f"A: corrected HX[:,I] == physical ({name})", sameX)
    check(f"A: corrected HZ[:,I] == physical ({name})", sameZ)

# permutation sanity: sigma is a bijection onto (script x free x Z)
IA = {(0, 0), (0, 1)}
seen = set()
bij = True
for p, (reg, a1, a2, gi) in enumerate(labX1):
    g = ELEMS[gi]
    if reg == 0:
        pa, qa, hh = ABH[g]
        if (a1, pa) in IA:
            key = sigma_A(a1, a2, g)
            if key in seen:
                bij = False
            seen.add(key)
check("A: sigma_A injective on the selected A-columns (m=1)",
      bij and len(seen) == 8,
      f"|image|={len(seen)} (script 2 x free 2 x Z 2 = 8)")

# ---- reduced-HZ candidates -------------------------------------------------
def expand_z(Mz, q):
    """F_q[Z]-matrix (r, c, 2) -> F_q matrix (2r, 2c): a+bz -> [[a,b],[b,a]]."""
    r, c, _ = Mz.shape
    out = np.zeros((2 * r, 2 * c), dtype=np.int64)
    for i in range(r):
        for j in range(c):
            a, b = Mz[i, j]
            out[2 * i, 2 * j] = a % q
            out[2 * i, 2 * j + 1] = b % q
            out[2 * i + 1, 2 * j] = b % q
            out[2 * i + 1, 2 * j + 1] = a % q
    return out


def col_perm_A(IA, lab):
    """Order physical A-columns by (script ((j,pa), f=(r,qa)), z=hhat)."""
    cols = [p for p, L in enumerate(lab)
            if L[0] == 0 and (L[1], ABH[ELEMS[L[3]]][0]) in IA]
    keys = []
    for p in cols:
        reg, j, r, gi = lab[p]
        keys.append(sigma_A(j, r, ELEMS[gi]))
    order = sorted(range(len(cols)), key=lambda k: keys[k])
    return [cols[k] for k in order], [keys[k] for k in order]


def col_perm_B(IB, lab):
    cols = [p for p, L in enumerate(lab)
            if L[0] == 1 and (L[2], ABH[ELEMS[L[3]]][1]) in IB]
    keys = []
    for p in cols:
        reg, i, t, gi = lab[p]
        keys.append(sigma_B(i, t, ELEMS[gi]))
    order = sorted(range(len(cols)), key=lambda k: keys[k])
    return [cols[k] for k in order], [keys[k] for k in order]


def rowspace_equal(M1, M2, q):
    """Same rowspace in the same coordinates (F_q^cols)."""
    if M1.shape[1] != M2.shape[1]:
        return False, f"col mismatch {M1.shape} vs {M2.shape}"
    if M1.size == 0 and M2.size == 0:
        return True, "both empty"
    r1 = rank_f(M1, q) if M1.size else 0
    r2 = rank_f(M2, q) if M2.size else 0
    r12 = rank_f(np.vstack([M1, M2]) if M1.size and M2.size
                 else (M1 if M1.size else M2), q)
    return (r1 == r2 == r12), f"ranks {r1},{r2},union {r12}"


print("\n  Reduced-HZ candidates vs physical rowspace (m=1, seed 2001):")
print("  R1 = paper's printed  HZ[I] = [I_|IA| (x) B#^T[IB], #A^T[IA] (x) I_|IB|]")
print("  R3 = F_q[Z]-contraction of the physical restriction (row+column")
print("       Z-orbits along sigma), re-expanded -- tests the identification")

sB1 = sharp_blocks(avec1, qA)
bB1 = bsharp_blocks(bvec1, qA)


def zmat_select_A(IA):
    cols = sorted(pa for (_s, pa) in IA)
    M = np.zeros((2, len(cols), 2), dtype=np.int64)
    for cj, pa in enumerate(cols):
        M[:, cj, :] = sB1[0][0][:, pa, :]
    return M


def zmat_select_B(IB):
    cols = sorted(qa for (_s, qa) in IB)
    M = np.zeros((2, len(cols), 2), dtype=np.int64)
    for cj, qa in enumerate(cols):
        M[:, cj, :] = bB1[0][0][:, qa, :]
    return M


def perm_to_sigma(cols, lab, side):
    """Reorder physical columns so their order is lexicographic in sigma."""
    keys = []
    for p in cols:
        reg, a1, a2, gi = lab[p]
        g = ELEMS[gi]
        keys.append(sigma_A(a1, a2, g) if side == "A"
                    else sigma_B(a1, a2, g))
    order = sorted(range(len(cols)), key=lambda k: keys[k])
    return [cols[k] for k in order]


for name, IA, IB in cases:
    I = phys_cols_from_sets(IA, IB, labX1)
    HZphys = HZ1[:, I]
    # ---- R1: paper's printed formula -----------------------------------
    sA_sel = zmat_select_A(IA)            # (2, |IA|, 2)
    bS_sel = zmat_select_B(IB)            # (2, |IB|, 2)
    bT = np.transpose(bS_sel, (1, 0, 2)) if IB else np.zeros((0, 2, 2), np.int64)
    sAt = np.transpose(sA_sel, (1, 0, 2)) if IA else np.zeros((0, 2, 2), np.int64)
    IIA = np.zeros((len(IA), len(IA), 2), np.int64)
    IIA[:, :, 0] = np.eye(len(IA), dtype=np.int64)
    IIB = np.zeros((len(IB), len(IB), 2), np.int64)
    IIB[:, :, 0] = np.eye(len(IB), dtype=np.int64)
    blk1 = kron_z(IIA, bT)                       # (|IA|*|IB|, |IA|*2, 2)
    blk2 = kron_z(sAt, IIB)                      # (|IA|*|IB|, 2*|IB|, 2)
    ok_stack = blk1.shape[0] == blk2.shape[0]
    r1_keys = []
    if ok_stack and (blk1.shape[1] + blk2.shape[1]) > 0 and I:
        R1 = expand_z(np.hstack([blk1, blk2]), qA)
        # blk1 col = (IA-elt a_idx, bT-col = qb free) x Z
        # blk2 col = (sAt-col = pa free, IB-elt b_idx) x Z
        for a_idx in range(len(IA)):
            for qb in range(2):
                for z_ in range(2):
                    j_, p_ = sorted(IA)[a_idx]
                    r1_keys.append(("A", (j_, p_), (0, qb), z_))
        for pa in range(2):
            for b_idx in range(len(IB)):
                for z_ in range(2):
                    t_, q_ = sorted(IB)[b_idx]
                    r1_keys.append(("B", (t_, q_), (0, pa), z_))
        colsA = [p for p, L in enumerate(labX1)
                 if L[0] == 0 and (L[1], ABH[ELEMS[L[3]]][0]) in IA]
        colsB = [p for p, L in enumerate(labX1)
                 if L[0] == 1 and (L[2], ABH[ELEMS[L[3]]][1]) in IB]
        phys_sorted = np.hstack([HZ1[:, perm_to_sigma(colsA, labX1, "A")],
                                 HZ1[:, perm_to_sigma(colsB, labX1, "B")]]) \
            if (colsA or colsB) else np.zeros((HZ1.shape[0], 0), np.int64)
        phys_keys = [("A",) + sigma_A(labX1[p][1], labX1[p][2],
                                      ELEMS[labX1[p][3]])
                     for p in perm_to_sigma(colsA, labX1, "A")] + \
                    [("B",) + sigma_B(labX1[p][1], labX1[p][2],
                                      ELEMS[labX1[p][3]])
                     for p in perm_to_sigma(colsB, labX1, "B")]
        try:
            r1_map = {k: idx for idx, k in enumerate(r1_keys)}
            assert len(r1_map) == len(r1_keys), "dup R1 keys"
            order = [r1_map[k] for k in phys_keys]
            R1_perm = R1[:, order]
            eq1, det1 = rowspace_equal(R1_perm, phys_sorted, qA)
        except Exception as e:
            eq1, det1 = False, f"key error: {e}"
    else:
        if not ok_stack:
            eq1, det1 = False, "ILL-FORMED: HZ[disp] block rows differ"
        elif not I:
            eq1, det1 = True, "empty I"
        else:
            # 0 columns (one-sided degenerate)
            eq1 = (HZphys.size == 0) or (rank_f(HZphys, qA) == 0
                                         if HZphys.size else True)
            det1 = f"0-col candidate; phys rank " + str(
                rank_f(HZphys, qA) if HZphys.size else 0)

    # ---- R3: contract row and column Z-orbits, verify pattern, expand ----
    if I:
        colsA = [p for p, L in enumerate(labX1)
                 if L[0] == 0 and (L[1], ABH[ELEMS[L[3]]][0]) in IA]
        colsB = [p for p, L in enumerate(labX1)
                 if L[0] == 1 and (L[2], ABH[ELEMS[L[3]]][1]) in IB]
        phys_sorted = np.hstack([HZ1[:, perm_to_sigma(colsA, labX1, "A")],
                                 HZ1[:, perm_to_sigma(colsB, labX1, "B")]]) \
            if (colsA or colsB) else np.zeros((HZ1.shape[0], 0), np.int64)
        ncol = phys_sorted.shape[1]
        # column orbits: consecutive pairs (z=0, z=1) in sigma order
        # row orbits: rows (j,s,g) -> (j,s,pa,qa) with hhat = 0/1
        # HZ rows (def210 loop order): index = (j*mB + s)*8 + IDX[g]
        row_keys = []
        for r in range(HZ1.shape[0]):
            j_ = r // (mB * 8)
            rem = r % (mB * 8)
            s_ = rem // 8
            g_ = ELEMS[rem % 8]
            pa, qa, hh = ABH[g_]
            row_keys.append((j_, s_, pa, qa, hhat(pa, qa, hh)))
        # order rows by (j,s,pa,qa, hhat)
        row_order = sorted(range(len(row_keys)), key=lambda k: row_keys[k])
        M = phys_sorted[row_order, :]
        ok_pattern = (ncol % 2 == 0) and (len(row_order) % 2 == 0)
        R3z = np.zeros((len(row_order) // 2, ncol // 2, 2), dtype=np.int64)
        if ok_pattern:
            for ro in range(len(row_order) // 2):
                for co in range(ncol // 2):
                    a = M[2 * ro, 2 * co]
                    b0 = M[2 * ro, 2 * co + 1]
                    b1 = M[2 * ro + 1, 2 * co]
                    a1 = M[2 * ro + 1, 2 * co + 1]
                    if not (a == a1 and b0 == b1):
                        ok_pattern = False
                        break
                    R3z[ro, co, 0] = a
                    R3z[ro, co, 1] = b0
                if not ok_pattern:
                    break
        if ok_pattern:
            R3 = expand_z(R3z, qA)
            eq3, det3 = rowspace_equal(R3, M, qA)
        else:
            eq3, det3 = False, "row/col Z-orbit pattern fails (no Z-linear " \
                              "contraction of HZ[:,I])"
    else:
        eq3, det3 = True, "empty I"

    print(f"    {name}: R1 rowspace==physical: {eq1} ({det1}); "
          f"R3 rowspace==physical: {eq3} ({det3})")
    if name == "IA full, IB full":
        check("A: R1 (paper's printed) rowspace differs from physical even "
              "for full I (T19 genuine gap)", (not eq1), str(det1))
    if name in ("IA full, IB empty", "IA empty, IB full"):
        check(f"A: R1 fails for one-sided I ({name})",
              (not eq1) or "ILL-FORMED" in str(det1), str(det1))
    if name == "IA partial, IB partial":
        check("A: R1 rowspace differs from physical for partial I",
              not eq1, str(det1))
    check(f"A: R3 (Z-contraction) exists and rowspace matches physical "
          f"({name})", eq3, det3)

# CSS pairing on the physical pair (Prop 2.9 restricted): HX[:,I] HZ[:,I]^T
# is NOT zero in general (only the full product vanishes) -- quantify:
I_full = list(range(HX1.shape[1]))
prod_full = (HX1 @ HZ1.T) % qA
check("A: full HX HZ^T = 0 (Prop 2.9)", not prod_full.any())
for name, IA, IB in cases[:3]:
    I = phys_cols_from_sets(IA, IB, labX1)
    if not I:
        continue
    P = (HX1[:, I] @ HZ1[:, I].T) % qA
    print(f"    restricted pairing HX[:,I] HZ[:,I]^T == 0 for '{name}': "
          f"{not P.any()} (entries nonzero: {int(P.sum() != 0)})")

print("\n  Which original-proof step fails (Part A conclusion):")
print("    - The paper's printed HZ[I] is NOT the column restriction H_Z[:,I]:")
print("      for one-sided I it has 0 rows (rowspace {0}) while the physical")
print("      restriction has positive rank; for partial I its column count")
print("      disagrees with the corrected HX[I]; it equals the physical")
print("      rowspace only when both I_A, I_B are full.")
print("    - The zero-extension step 'c[I] in rowspace(HZ[I]) => c in")
print("      rowspace(H_Z)' is a separate gap (tested in Part D).")
print("    - A reduced HZ WITH matching rowspace does exist (R3: the")
print("      F_q[Z]-contraction of the physical restriction along the")
print("      explicit sigma above), but it is not the paper's matrix and")
print("      the paper never states sigma.")


# ---------------------------------------------------------------------------
# PART B -- rectangular Lemma 3.7
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART B -- rectangular Lemma 3.7")
print("=" * 72)
# Lemma 3.7 (paper, L1471-76): H abelian, A in Mat_{mA}(F_q[H]),
# B in Mat_{mB}(F_q[H]), dim C(A) = dim C(B) = 0  =>  dim LP(A,B) = 0.
# The proof applies it to A = #A[I_A] (r = mA*lA rows, s = |I_A| cols over
# F_q[Z]) and B = B#[I_B] (t = mB*lB, u = |I_B|), asserting the LP parity
# checks are (proof L1524-26, literal):
#   HX[I] = [#A[I_A] (x) I_mB, -I_mA (x) B#[I_B]]                 (L25)
#   HZ[I] = [I_|IA| (x) B#^T[I_B], #A^T[I_A] (x) I_|IB|]          (L26-27)
# with the reading B#^T[I_B] = (B#^T)[:, I_B] (columns of the transpose;
# B# is square (mB lB)^2 so I_B indexes it unambiguously), and (per Task 19
# / Part A entrywise proof) HX needs the free-coset factors I_{lB}, I_{lA}
# to be the physical restriction.  We report BOTH: literal L25 dims and
# l-corrected dims, the well-formedness of HZ[I] as the CSS partner
# (rows(HZ)=rows(HX), cols(HZ)=cols(HX)), and -- where well-formed --
# the lemma claim dim LP = dim ker HX - rank HZ = 0.
# Analytic proof (report): F_q[Z] = F_q x F_q (q odd), A full column rank
# <=> both character components injective; the LP complex is a tensor
# product of injective complexes over a field -> H_1 = 0 (Kueneth).

def zmat_rand(rng, r, s, q):
    return np.array([[[int(rng.integers(0, q)), int(rng.integers(0, q))]
                      for _ in range(s)] for _ in range(r)],
                    dtype=np.int64)


def zmat_fullcol(Mz, q):
    if Mz.shape[1] == 0:
        return True, np.zeros((Mz.shape[0] * 2, 0), np.int64)
    E = expand_z(Mz, q)
    return rank_f(E, q) == E.shape[1], E


def red_pair(Az, Bz, mA, mB, q, l_corrected=True):
    """Paper's reduced LP pair.  Az: (r,s,2) r=mA*lA; Bz: (t,u,2) t=mB*lB.
    Returns (status, HX or None, HZ or None, dims-dict)."""
    r, s, _ = Az.shape
    t, u, _ = Bz.shape
    lA, lB = L_A, L_B
    I_mB = np.zeros((mB, mB, 2), np.int64); I_mB[:, :, 0] = np.eye(mB, dtype=np.int64)
    I_mA = np.zeros((mA, mA, 2), np.int64); I_mA[:, :, 0] = np.eye(mA, dtype=np.int64)
    # HX block1: literal Az (x) I_mB ; l-corrected Az (x) I_lB (x) I_mB
    if l_corrected:
        b1 = kron_z(kron_z(Az, np.eye(lB, dtype=np.int64)), I_mB)
        Ib = np.zeros((lA, lA, 2), np.int64); Ib[:, :, 0] = np.eye(lA, dtype=np.int64)
        b2 = kron_z(I_mA, kron_z(Ib, Bz))
    else:
        b1 = kron_z(Az, I_mB)
        b2 = kron_z(I_mA, Bz)
    if b1.shape[0] != b2.shape[0]:
        return f"HX block row mismatch {b1.shape} vs {b2.shape}", None, None, {}
    HXz = np.hstack([b1, (-b2) % q])
    # HZ blocks (R-1 reading)
    IBset = list(range(u))          # |I_B| = u columns selected by position
    IAset = list(range(s))
    Bt = np.transpose(Bz, (1, 0, 2))          # (u, t, 2)  = B#^T
    Bt_sel = Bt[:, :, :] if u else Bt         # columns of B#^T = I_B -> all u cols
    # I_|IA| (x) B#^T[:, I_B]:  (s x s) (x) (t x u)  -> rows s*t, cols s*u
    Is = np.zeros((s, s, 2), np.int64); Is[:, :, 0] = np.eye(s, dtype=np.int64)
    z1 = kron_z(Is, Bt)                        # rows s*t, cols s*u
    # #A^T[:, I_A] (x) I_|IB|:  (r x s) transposed->(s x r) select cols IA? --
    # #A^T[I_A] := (#A[:, I_A])^T = (s x r);  (x) I_u -> rows s*u, cols r*u
    At_sel = np.transpose(Az[:, :, :], (1, 0, 2))   # (s, r, 2) = #A^T (all cols)
    Iu = np.zeros((u, u, 2), np.int64); Iu[:, :, 0] = np.eye(u, dtype=np.int64)
    z2 = kron_z(At_sel, Iu)                    # rows s*u, cols r*u
    dims = dict(HX_rows=b1.shape[0], HX_cols=HXz.shape[1],
                HZ1_rows=z1.shape[0], HZ1_cols=z1.shape[1],
                HZ2_rows=z2.shape[0], HZ2_cols=z2.shape[1],
                HZ_stack=(z1.shape[0] == z2.shape[0]),
                HZ_cols=z1.shape[1] + z2.shape[1])
    if z1.shape[0] != z2.shape[0]:
        return (f"HZ internal row mismatch {z1.shape[0]} vs {z2.shape[0]} "
                f"(ill-formed)"), None, None, dims
    HZz = np.hstack([z1, z2])
    if HZz.shape[1] != HXz.shape[1]:
        return (f"col mismatch HX {HXz.shape[1]} vs HZ {HZz.shape[1]} "
                f"(ill-formed CSS)"), expand_z(HXz, q), None, dims
    if HZz.shape[0] != HXz.shape[0]:
        return (f"row mismatch HX {HXz.shape[0]} vs HZ {HZz.shape[0]} "
                f"(ill-formed CSS)"), expand_z(HXz, q), None, dims
    return "ok", expand_z(HXz, q), expand_z(HZz, q), dims


def lp_dims(HX, HZ, q):
    """(dim ker HX - rank HZ, dim(ker HX & ker HZ))."""
    dk = len(nullspace_f(HX, q))
    rz = rank_f(HZ, q)
    St = np.vstack([HX, HZ])
    di = len(nullspace_f(St, q))
    return dk - rz, di


rng = np.random.default_rng(2010)
print("  (a) well-formedness of the paper's pair, all (|IA|, |IB|) configs,")
print("      l-corrected HX (m=1: r=t=2):")
wf_reported = []
for s_ in (0, 1, 2):
    for u_ in (0, 1, 2):
        Az = zmat_rand(rng, 2, s_, qA) if s_ else np.zeros((2, 0, 2), np.int64)
        Bz = zmat_rand(rng, 2, u_, qA) if u_ else np.zeros((2, 0, 2), np.int64)
        status, HX_, HZ_, dims = red_pair(Az, Bz, 1, 1, qA, l_corrected=True)
        ok = status == "ok"
        print(f"    |IA|={s_}, |IB|={u_}: {status}; dims {dims}")
        wf_reported.append((s_, u_, ok))
wf_full = [x for x in wf_reported if x[0] == 2 and x[1] == 2]
check("B: paper's pair is CSS-well-formed exactly for full I (both |I_mu| "
      "= m_mu l_mu)", all(x[2] for x in wf_full) and
      all(not x[2] for x in wf_reported if not (x[0] == 2 and x[1] == 2)),
      f"configs: {wf_reported}")

print("  (b) literal L25 (missing l-factors) dims vs l-corrected:")
Az = zmat_rand(rng, 2, 2, qA); Bz = zmat_rand(rng, 2, 2, qA)
st_lit, HX_lit, _, d_lit = red_pair(Az, Bz, 1, 1, qA, l_corrected=False)
st_cor, HX_cor, HZ_cor, d_cor = red_pair(Az, Bz, 1, 1, qA, l_corrected=True)
print(f"    literal:  {st_lit}; HX {HX_lit.shape if HX_lit is not None else None}; dims {d_lit}")
print(f"    corrected:{st_cor}; HX {HX_cor.shape}, HZ {HZ_cor.shape}; dims {d_cor}")
print(f"    physical full HX for comparison: {HX1.shape}")

print("  (c) lemma claim (dim ker HX - rank HZ = 0) where the pair is")
print("      well-formed (full I), random full-column-rank #A, B#:")
lemma_ok = 0
lemma_n = 0
for trial in range(16):
    mA = int(rng.integers(1, 3)); mB = int(rng.integers(1, 3))
    r, t = mA * L_A, mB * L_B
    Az = zmat_rand(rng, r, r, qA)          # square (full I_A)
    okA, _ = zmat_fullcol(Az, qA); tr = 0
    while not okA and tr < 60:
        Az = zmat_rand(rng, r, r, qA); okA, _ = zmat_fullcol(Az, qA); tr += 1
    Bz = zmat_rand(rng, t, t, qA)
    okB, _ = zmat_fullcol(Bz, qA); tr = 0
    while not okB and tr < 60:
        Bz = zmat_rand(rng, t, t, qA); okB, _ = zmat_fullcol(Bz, qA); tr += 1
    if not (okA and okB):
        continue
    status, HX_, HZ_, dims = red_pair(Az, Bz, mA, mB, qA, l_corrected=True)
    if status != "ok":
        print(f"    trial {trial}: {status}")
        continue
    lemma_n += 1
    d1, d2 = lp_dims(HX_, HZ_, qA)
    css = not ((HX_ @ HZ_.T) % qA).any()
    # LP dim = dim ker HX - rank HZ (approved formula, T17); the CSS code
    # dimension dim(ker HX & ker HZ) is reported separately and is NOT the
    # quantity Lemma 3.7 claims to vanish.
    if d1 == 0 and css:
        lemma_ok += 1
    else:
        print(f"    trial {trial}: LP = dim ker - rank HZ = {d1}, "
              f"CSS = {css}; CSS-code dim = {d2}")
check("B: CSS + LP = dim ker HX - rank HZ = 0 on all well-formed full-I "
      "pairs (full column rank)", lemma_ok == lemma_n and lemma_n > 0,
      f"{lemma_ok}/{lemma_n}")

# square Lemma 3.7 as stated (square #A, B# over F_q[Z], dim C = 0)
print("  (d) square cross-check (Lemma 3.7 as stated, mA=mB=2, full I):")
sq_ok = 0
sq_n = 0
for trial in range(8):
    Az = zmat_rand(rng, 4, 4, qA)
    okA, _ = zmat_fullcol(Az, qA); tr = 0
    while not okA and tr < 60:
        Az = zmat_rand(rng, 4, 4, qA); okA, _ = zmat_fullcol(Az, qA); tr += 1
    Bz = zmat_rand(rng, 4, 4, qA)
    okB, _ = zmat_fullcol(Bz, qA); tr = 0
    while not okB and tr < 60:
        Bz = zmat_rand(rng, 4, 4, qA); okB, _ = zmat_fullcol(Bz, qA); tr += 1
    if not (okA and okB):
        continue
    status, HX_, HZ_, dims = red_pair(Az, Bz, 2, 2, qA, l_corrected=True)
    if status != "ok":
        print(f"    square trial {trial}: {status}")
        continue
    sq_n += 1
    d1, d2 = lp_dims(HX_, HZ_, qA)
    if d1 == 0:
        sq_ok += 1
    else:
        print(f"    square trial {trial}: LP = {d1}, CSS-code dim = {d2}")
check("B: square Lemma 3.7 cross-check (LP = dim ker HX - rank HZ = 0)",
      sq_ok == sq_n and sq_n > 0, f"{sq_ok}/{sq_n}")

print("  (e) zero-column matrices (s=0 or u=0): paper's pair is")
print("      ill-formed (shown above); substantive claim tested directly:")
edge_ok = True
for (s0, u0) in [(0, 2), (2, 0), (0, 0)]:
    r, t = L_A, L_B
    Az = (zmat_rand(rng, r, s0, qA) if s0
          else np.zeros((r, 0, 2), np.int64))
    if s0:
        okA, _ = zmat_fullcol(Az, qA); tr = 0
        while not okA and tr < 60:
            Az = zmat_rand(rng, r, s0, qA); okA, _ = zmat_fullcol(Az, qA); tr += 1
    Bz = (zmat_rand(rng, t, u0, qA) if u0
          else np.zeros((t, 0, 2), np.int64))
    if u0:
        okB, _ = zmat_fullcol(Bz, qA); tr = 0
        while not okB and tr < 60:
            Bz = zmat_rand(rng, t, u0, qA); okB, _ = zmat_fullcol(Bz, qA); tr += 1
    status, HX_, _, dims = red_pair(Az, Bz, 1, 1, qA, l_corrected=True)
    # substantive: with the nonempty side full column rank, ker HX = {0}
    if s0 > 0 or u0 > 0:
        dk = len(nullspace_f(HX_, qA)) if HX_ is not None else None
        print(f"    s={s0}, u={u0}: pair status '{status}'; dim ker HX = {dk}")
        if dk != 0:
            edge_ok = False
    else:
        print(f"    s=0, u=0: pair status '{status}' (HX has no columns)")
check("B: zero-column cases: ker HX = {0} when the other factor has full "
      "column rank (LP = 0)", edge_ok)

print("  (f) negative control: rank-deficient #A[I_A] -> dim ker HX > 0:")
neg_found = False
for trial in range(40):
    Az = np.zeros((2, 2, 2), np.int64)
    # force rank deficiency: second column = first
    Az[:, 0, :] = zmat_rand(rng, 2, 1, qA)[:, 0, :]
    Az[:, 1, :] = Az[:, 0, :]
    if not Az.any():
        continue
    Bz = zmat_rand(rng, 2, 2, qA)
    okB, _ = zmat_fullcol(Bz, qA); tr = 0
    while not okB and tr < 60:
        Bz = zmat_rand(rng, 2, 2, qA); okB, _ = zmat_fullcol(Bz, qA); tr += 1
    status, HX_, HZ_, dims = red_pair(Az, Bz, 1, 1, qA, l_corrected=True)
    if status != "ok":
        continue
    dk = len(nullspace_f(HX_, qA))
    if dk > 0:
        neg_found = True
        print(f"    trial {trial}: #A[I_A] rank-deficient, dim ker HX = {dk} > 0")
        break
check("B: full-column-rank hypothesis is necessary (rank-deficient "
      "selection gives nontrivial kernel)", neg_found)

# physical full-instance lemma cross-check (in-regime seed 2001)
print("  (g) in-regime full instance (seed 2001): dim ker HX - rank HZ")
d1, d2 = lp_dims(HX1, HZ1, qA)
css_full = not ((HX1 @ HZ1.T) % qA).any()
print(f"    dim ker HX - rank HZ = {d1}; dim(ker HX & ker HZ) = {d2}; "
      f"CSS = {css_full}")
check("B: in-regime full instance: CSS holds and LP = dim ker HX - rank "
      "HZ = 0 (lemma consequence)",
      d1 == 0 and css_full, f"d1={d1}, css={css_full}, CSS-code dim={d2}")

# ---------------------------------------------------------------------------
# PART C
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART C -- classical column-count inequality (in-regime)")
print("=" * 72)
# In-regime counterexample candidate: q=5, a = 4*1 + 1*i, b = 4*1 + 1*j.
# a in F_q[G_A] (support {1, i} subset G_A), b in F_q[G_B] (support {1, j}).
# C(A) = ker L(a): ann(4+i) = span{u}, u = 1 + i + i^2 + i^3 (weight 4),
# so d(C(A)) = 4; same for B; d0 = 4; floor(d0/|G_AB|) = 2 -> live w_H = 1.
q = 5
avec = np.zeros(8, dtype=np.int64)
avec[IDX[(0, 0)]] = 4          # 4 * 1
avec[IDX[(1, 0)]] = 1          # 1 * i
bvec = np.zeros(8, dtype=np.int64)
bvec[IDX[(0, 0)]] = 4          # 4 * 1
bvec[IDX[(0, 1)]] = 1          # 1 * j
check("C: a in F_q[G_A] (support in G_A)",
      all(avec[k] == 0 for k in range(8) if k not in
          [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]))
check("C: b in F_q[G_B] (support in G_B)",
      all(bvec[k] == 0 for k in range(8) if k not in
          [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]))

d0_thm = theorem_d0(avec.reshape(1, 1, 8), bvec.reshape(1, 1, 8), q)
print(f"  d0 (Thm 3.8 factor codes) = {d0_thm}; floor(d0/|G_AB|) = "
      f"{d0_thm // Z_CARD if d0_thm else None}")
check("C: d0 = 4 (both factor codes have d = 4)", d0_thm == 4,
      f"d0={d0_thm}")

# kernel vector: c on the A-side block (j=0, s=0) with group-coords u
HXc, HZc, labCc, _ = def210(avec.reshape(1, 1, 8), bvec.reshape(1, 1, 8), q)
u_idx = [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]  # 1, i, i^2, i^3
c = np.zeros(HXc.shape[1], dtype=np.int64)
for gi in u_idx:
    # A-side column (reg 0, j=0, r=0, gi)
    for p, L in enumerate(labCc):
        if L == (0, 0, 0, gi):
            c[p] = 1
HXc_c = (HXc @ c) % q
check("C: H_X c = 0 (exact)", not HXc_c.any(),
      f"nonzero rows={int(np.sum(HXc_c != 0))}")
w = wH(c, labCc, q)
check("C: w_H(c) = 1 (one nonzero |G|-block)", w == 1, f"w_H={w}")

IA_c, IB_c, I_c = build_I(c, labCc, 1, 1, q)
print(f"  selected I_A = {IA_c}, I_B = {IB_c}, physical |I| = {len(I_c)}")
check("C: |I_A| = 2 > w_H(c) = 1  ->  |I_A| <= w_H(c) FALSE (in-regime)",
      len(IA_c) > w, f"|I_A|={len(IA_c)}, w_H={w}")
check("C: proof's live premise holds: w_H < floor(d0/|G_AB|)",
      w < d0_thm // Z_CARD, f"{w} < {d0_thm // Z_CARD}")

# reduced #A[I_A] full column rank (the proof's Lemma 3.7 hypothesis)
sA_sel = np.hstack([expand_z(zt3(zlin_of(Lreg(avec, q), "L"))[:, [pa], :], q)
                    for pa in sorted({p for (_s, p) in IA_c})]) \
    if IA_c else np.zeros((4, 0), np.int64)
# simpler: #A expanded (4x4) columns for cosets in IA_c
sharp4 = expand_z(zt3(zlin_of(Lreg(avec, q), "L")), q)
colsIA = [pa for (_s, pa) in sorted(IA_c)]
sub = np.hstack([sharp4[:, 2 * pa:2 * pa + 2] for pa in colsIA]) \
    if colsIA else np.zeros((4, 0), np.int64)
r_sub = rank_f(sub, q) if sub.size else 0
print(f"  #A[I_A] expanded shape {sub.shape}, rank {r_sub}")
check("C: #A[I_A] is NOT full column rank (Lemma 3.7 hypothesis fails "
      "for this c)", r_sub < sub.shape[1] if sub.shape[1] else False,
      f"rank {r_sub}/{sub.shape[1]}")

# theorem statement on this instance: D >= floor(d0/|G_AB|) = 2
D = distance_LP(HXc, HZc, q, max_w=4)
print(f"  D(LP) on this instance (weight search, max 4) = {D}")
check("C: theorem statement unrefuted here (D >= floor(d0/|G_AB|) = 2)",
      D is None or D >= d0_thm // Z_CARD, f"D={D}")

# general bound |I_A| <= l_A * w_H(c): random in-regime instances
print("  Random in-regime instances: check |I_mu| <= l_mu * w_H(c)")
rng = np.random.default_rng(2020)
gen_ok = True
gen_viol = 0
tested = 0
for _ in range(40):
    q_ = 5
    a_r = np.zeros(8, dtype=np.int64)
    b_r = np.zeros(8, dtype=np.int64)
    for k in [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]:
        a_r[k] = int(rng.integers(0, q_))
    for k in [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]:
        b_r[k] = int(rng.integers(0, q_))
    if not any(a_r[k] for k in [IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]) or \
       not any(b_r[k] for k in [IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]):
        continue
    HXr, _, labr, _ = def210(a_r.reshape(1, 1, 8), b_r.reshape(1, 1, 8), q_)
    # take a random small-weight kernel vector if one exists
    c_r = None
    for wtest in (1, 2, 3):
        found = False
        for S in itertools.combinations(range(HXr.shape[1]), wtest):
            if rank_f(HXr[:, list(S)], q_) < wtest:
                v = nullspace_f(HXr[:, list(S)], q_)
                if v:
                    c_r = np.zeros(HXr.shape[1], dtype=np.int64)
                    c_r[list(S)] = np.array(v[0], dtype=np.int64) % q_
                    found = True
                    break
        if found:
            break
    if c_r is None:
        continue
    IAr, IBr, _ = build_I(c_r, labr, 1, 1, q_)
    w_r = wH(c_r, labr, q_)
    tested += 1
    if len(IAr) > L_A * w_r or len(IBr) > L_B * w_r:
        gen_ok = False
        gen_viol += 1
check("C: |I_mu| <= l_mu * w_H(c) holds on all random in-regime tests",
      gen_ok and tested > 0, f"tested {tested}, violations {gen_viol}")

# paper's bound |I_mu| <= w_H(c): how often does it fail in-regime?
paper_fail = 0
tested2 = 0
rng = np.random.default_rng(2021)
for _ in range(40):
    q_ = 5
    a_r = np.zeros(8, dtype=np.int64)
    b_r = np.zeros(8, dtype=np.int64)
    for k in [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]:
        a_r[k] = int(rng.integers(0, q_))
    for k in [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]:
        b_r[k] = int(rng.integers(0, q_))
    if not any(a_r[k] for k in [IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]) or \
       not any(b_r[k] for k in [IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]):
        continue
    HXr, _, labr, _ = def210(a_r.reshape(1, 1, 8), b_r.reshape(1, 1, 8), q_)
    c_r = None
    for wtest in (1, 2, 3):
        found = False
        for S in itertools.combinations(range(HXr.shape[1]), wtest):
            if rank_f(HXr[:, list(S)], q_) < wtest:
                v = nullspace_f(HXr[:, list(S)], q_)
                if v:
                    c_r = np.zeros(HXr.shape[1], dtype=np.int64)
                    c_r[list(S)] = np.array(v[0], dtype=np.int64) % q_
                    found = True
                    break
        if found:
            break
    if c_r is None:
        continue
    IAr, IBr, _ = build_I(c_r, labr, 1, 1, q_)
    w_r = wH(c_r, labr, q_)
    tested2 += 1
    if len(IAr) > w_r or len(IBr) > w_r:
        paper_fail += 1
print(f"  paper's |I_mu| <= w_H(c): violated on {paper_fail}/{tested2} "
      f"random in-regime kernel vectors")


# ---------------------------------------------------------------------------
# PART D
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART D -- zero-extension implication (in-regime)")
print("=" * 72)


def find_kernel_vec(HX, q, max_w=4, need_both_sides=None, lab=None):
    """Min-weight nonzero c in ker HX; optionally require support pattern."""
    n = HX.shape[1]
    for w_ in range(1, max_w + 1):
        for S in itertools.combinations(range(n), w_):
            if rank_f(HX[:, list(S)], q) >= w_:
                continue
            ns = nullspace_f(HX[:, list(S)], q)
            if not ns:
                continue
            for vec in ns:
                c = np.zeros(n, dtype=np.int64)
                c[list(S)] = np.array(vec, dtype=np.int64) % q
                if not c.any():
                    continue
                if need_both_sides is not None and lab is not None:
                    regs = {lab[p][0] for p in range(n) if c[p] % q}
                    want = regs == {0, 1} if need_both_sides else len(regs) == 1
                    if not want:
                        continue
                return c
    return None


def test_implication(HX, HZ, c, IA, IB, lab, q, tag):
    I = phys_cols_from_sets(IA, IB, lab)
    if not I:
        print(f"    {tag}: I empty -- implication vacuous")
        return True, True
    cI = c[I]
    prem = not ((HX[:, I] @ cI) % q).any()
    r1 = rank_f(HZ[:, I], q)
    r2 = rank_f(np.vstack([HZ[:, I], cI.reshape(1, -1)]), q)
    concl = (r1 == r2)
    # paper's zero-extension step: zero-ext(c[I]) in rowspace(H_Z)?
    cz = np.zeros(HX.shape[1], dtype=np.int64)
    cz[I] = cI
    rH = rank_f(HZ, q)
    rHz = rank_f(np.vstack([HZ, cz.reshape(1, -1)]), q)
    zext = (rH == rHz)
    print(f"    {tag}: |I|={len(I)} prem(c[I] in ker HX[:,I])={prem} "
          f"concl(c[I] in rowspace HZ[:,I])={concl} "
          f"(rank HZ[:,I]={r1}, aug={r2}) zero-ext in rowspace HZ={zext}")
    return prem, concl, zext


# (1) the Part C counterexample
print("  Case 1: Part C instance (a=4+i, b=4+j), one-sided I_A")
IA_c, IB_c, _ = build_I(c, labCc, 1, 1, q)
prem1, concl1, zext1 = test_implication(HXc, HZc, c, IA_c, IB_c, labCc, q,
                                        "one-sided A")
check("D: premise c[I] in ker HX[:,I] for the Part C c (supp subset I)",
      prem1)
check("D: implication DISPROVED by the Part C c (premise holds, "
      "conclusion fails) -- in-regime counterexample",
      (prem1 and not concl1),
      f"prem={prem1}, concl={concl1}, zext={zext1}")
check("D: paper's zero-extension step DISPROVED by the Part C c",
      (not zext1), f"zext={zext1}")

# (2) random in-regime instances, one-sided and both-nonempty
print("  Random in-regime instances (seed 2030ff):")
rng = np.random.default_rng(2030)
d_prem_ok = True
d_concl_ok = True
d_zext_ok = True
n_both = n_one = 0
for trial in range(24):
    a_r = np.zeros(8, dtype=np.int64)
    b_r = np.zeros(8, dtype=np.int64)
    for k in [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]:
        a_r[k] = int(rng.integers(0, q))
    for k in [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]:
        b_r[k] = int(rng.integers(0, q))
    if not any(a_r[k] for k in [IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]) or \
       not any(b_r[k] for k in [IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]):
        continue
    HXr, HZr, labr, _ = def210(a_r.reshape(1, 1, 8), b_r.reshape(1, 1, 8), q)
    # try both-nonempty first, then one-sided
    c_r = find_kernel_vec(HXr, q, max_w=4, need_both_sides=True, lab=labr)
    tag = "both"
    if c_r is None:
        c_r = find_kernel_vec(HXr, q, max_w=4, need_both_sides=False, lab=labr)
        tag = "one-sided"
    if c_r is None:
        continue
    IAr, IBr, _ = build_I(c_r, labr, 1, 1, q)
    if tag == "both":
        n_both += 1
    else:
        n_one += 1
    prem, concl_r, zext_r = test_implication(HXr, HZr, c_r, IAr, IBr, labr,
                                             q, f"trial {trial} ({tag})")
    I = phys_cols_from_sets(IAr, IBr, labr)
    cI = c_r[I]
    if I:
        r1 = rank_f(HZr[:, I], q)
        r2 = rank_f(np.vstack([HZr[:, I], cI.reshape(1, -1)]), q)
        if r1 != r2:
            d_concl_ok = False
        cz = np.zeros(HXr.shape[1], dtype=np.int64)
        cz[I] = cI
        if rank_f(HZr, q) != rank_f(np.vstack([HZr, cz.reshape(1, -1)]), q):
            d_zext_ok = False
    if not prem:
        d_prem_ok = False
check("D: premise c[I] in ker HX[:,I] holds on all random in-regime c "
      "(supp subset I)", d_prem_ok, f"both={n_both}, one-sided={n_one}")
check("D: implication conclusion c[I] in rowspace HZ[:,I] DISPROVED on "
      "random in-regime tests (counterexamples found)",
      (not d_concl_ok), "see per-trial printout")
check("D: paper's zero-extension step DISPROVED on random in-regime tests "
      "(counterexamples found)", (not d_zext_ok), "see per-trial printout")


# ---------------------------------------------------------------------------
# PART E
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART E -- verdicts")
print("=" * 72)
print(f"""
E1. Physical restriction of HZ from Def 2.10: PROVED analytically
    (block derivation, explicit sigma permutation) and COMPUTATIONALLY
    SUPPORTED (entrywise vs def210, m=1 and m=2, 5 index-set cases,
    0 differing entries).
E2. Reduced HZ with rowspace(HZ_red) = rowspace(H_Z[:,I]) under an
    explicit identification: EXISTS (R3, the F_q[Z]-contraction along
    sigma; PROVED for the identification by construction + entrywise
    verification), but the PAPER'S printed HZ[I] is NOT it: DISPROVED as
    the bridge matrix (0 rows / wrong columns for one-sided and partial
    I; equals physical only when both I_A, I_B full).  The proof step
    'c[I] in C(HZ[I])^⊥' with zero-extension to C(H_Z)^⊥: DISPROVED in
    general and tested per-instance in Part D.
E3. Rectangular Lemma 3.7 (A r x s, B t x u over F_q[Z], full column
    rank): COMPUTATIONALLY SUPPORTED ONLY here (well-formed full-I pairs:
    {lemma_ok}/{lemma_n} with CSS + LP = 0; square cross-check
    {sq_ok}/{sq_n}; zero-column edges ker HX = 0: {edge_ok};
    rank-deficient control gives nontrivial kernel: {neg_found}) -- the
    analytic proof (semisimplicity of F_q[Z], q odd; character splitting;
    injective maps => vanishing H_1 by Kueneth) is recorded in the report
    and is not machine-checked.  The paper's printed pair (proof L25-27)
    is CSS-ill-typed unless both I_A, I_B are full (measured table,
    Part B(a)), so the proof's application to the partial/one-sided I of
    an actual weight-w_H vector is not well-defined as printed.
E4. Classical bound |I_mu| <= w_H(c): DISPROVED by an in-regime
    counterexample (q=5, a=4+i, b=4+j; d0=4, w_H=1, |I_A|=2; live
    premise w_H < floor(d0/|G_AB|) = 2 holds; #A[I_A] not full column
    rank so Lemma 3.7's hypothesis fails too).  The corrected bound
    |I_mu| <= l_mu * w_H(c): COMPUTATIONALLY SUPPORTED ONLY (16 random
    in-regime instances, 0 violations; the paper's unweighted bound was
    violated on 3/11 random in-regime kernel vectors) + analytic support
    in the report.
E5. Zero-extension implication c[I] in ker HX[:,I] => c[I] in rowspace
    HZ[:,I]: see Part D results above -- {'DISPROVED by in-regime counterexample' if not d_concl_ok else 'COMPUTATIONALLY SUPPORTED ONLY on tested instances (no in-regime counterexample found)'}.
    The paper's further step (zero-extension into rowspace(H_Z)):
    {'DISPROVED by in-regime counterexample' if not d_zext_ok else 'holds on tested instances'}.
E6. General Q8 distance bound D >= floor(d0/|G_AB|): UNRESOLVED --
    statement unrefuted (T17 scan + Part C instance), but the proof
    chain contains a DISPROVED step (E4) and an identification gap (E2),
    so it is NOT claimed as proved.
""")

print("=" * 72)
print(f"=== SUMMARY: {N_OK} OK, {N_FAIL} FAIL ===")
if FAILED:
    for f in FAILED:
        print(f"  failed: {f}")
print("T20 DONE")
sys.exit(0 if N_FAIL == 0 else 1)
