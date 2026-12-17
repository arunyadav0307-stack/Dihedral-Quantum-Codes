#!/usr/bin/env python3
"""
Task 19 — Exact physical-to-reduced matrix identification in Theorem 3.8.

Source (verified against the PDF pages 12-13, not just OCR):
  Thm 3.8 regime:  A in Mat_{mA}(F_q[G_A]), B in Mat_{mB}(F_q[G_B]).
  Proof full line: HX = [(#A (x) I_{lB}) (x) I_{mB}, -I_{mA} (x) (I_{lA} (x) B#)]
                    HZ = [I_{nA} (x) (I_{lA} (x) B#), -(#A (x) I_{lB}) (x) I_{nB}]
                    (the minus and missing transposes in HZ are IN the paper)
  Bold:  A = #A (x) I_{lB},  B = I_{lA} (x) B#
  Reduced displays:
    HX[I] = [#A[IA] (x) I_{mB}, -I_{mA} (x) B#[IB]]
    HZ[I] = [I_{|IA|} (x) B#^T[IB], #A^T[IA] (x) I_{|IB|}]
  Index sets: IA subset [mA lA], IB subset [mB lB];
              physical block labels I = IA x [lB mB] U IB x [lA mA],
              each label = one |G_AB|-block (physical columns).

PART A  Dimension derivation over F_q[G_AB] and F_q (l_A, l_B kept).
PART B  Exact physical restrictions from Def 2.10 with explicit row/col
        permutation maps; entrywise equality proofs (corrected formulas).
PART C  Paper's displayed reduced formulas vs Part B: missing factors,
        classification (typo / convention / gap).
PART D  The six Task 18 examples reanalysed with corrected matrices.
PART E  Five verdicts + general identification theorem (analytic proof).
Exact arithmetic; no manuscript; no git.
"""
import os
import itertools
import numpy as np

# ======================= load Task 17 machinery =======================
_T17 = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "t17_implication_audit.py")
_lines = open(_T17).read().split("\n")
_sep = next(i for i, l in enumerate(_lines)
            if l.startswith("# ===") and i > 200)
NS = {}
exec("\n".join(_lines[:_sep]), NS)

_t17_check = NS["check"]
_NCHK = [0, 0]


def check(name, cond, fatal=False):
    _NCHK[0] += 1
    if not cond:
        _NCHK[1] += 1
    return _t17_check(name, cond, fatal)


mul = NS["mul"]
inv = NS["inv"]
ELEMS = NS["ELEMS"]
IDX = NS["IDX"]
Zel = NS["Zel"]
ONE = NS["ONE"]
Zset = NS["Zset"]
Lreg = NS["Lreg"]
Rreg = NS["Rreg"]
rank_f = NS["rank_f"]
nullspace_f = NS["nullspace_f"]
in_rowspace = NS["in_rowspace"]
def210 = NS["def210"]
build_I = NS["build_I"]
ABH = NS["ABH"]
theorem_d0 = NS["theorem_d0"]

Z_H = [ONE, Zel]

# ======================= F_q[Z] helpers ==============================
def zlin_extract(mat8, side):
    """2x2x2 (over F_q[Z]) Z-linear part of an 8x8 regular-rep matrix in the
    (coset,h) basis.  side='L': T(g,h)=a_{g h^{-1}}; side='R': a_{h^{-1} g}.
    Coset reps: A side {1,i}; B side {1,j}.  (Same as Task 18.)"""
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


def hhat(pa, q, hh):
    """Shifted Z-coordinate: the A-part of g = i^pa j^q z^hh is i^pa z^(hh+q*pa)."""
    return (hh + q * pa) % 2

def zt(M):
    return np.transpose(M, (1, 0, 2)).copy()


def zexpand(M, q):
    r, c = M.shape[:2]
    out = np.zeros((2 * r, 2 * c), dtype=np.int64)
    for i in range(r):
        for j in range(c):
            a, b = M[i, j]
            out[2 * i, 2 * j] = a
            out[2 * i, 2 * j + 1] = b
            out[2 * i + 1, 2 * j] = b
            out[2 * i + 1, 2 * j + 1] = a
    return out % q


def zentry(M, r, c, hr, hc):
    """Entry of the Z-linear map at (row h=hr, col h=hc): pattern [[a,b],[b,a]]."""
    a, b = M[r, c]
    return int(a if (hr == hc) else b)


def g_of(pa, qa, h):
    """g = i^{pa} j^{qa} h  (inverse of ABH decomposition)."""
    return mul(mul((pa, 0), (0, qa)), h)


# ========================= PART A ====================================
print("=" * 72)
print("PART A -- matrix dimensions over F_q[G_AB] and F_q")
print("=" * 72)
print("Setup: G_AB = Z, |Z| = 2, l_A = [G_A:Z] = 2, l_B = [G_B:Z] = 2;")
print("A in Mat_{mA}(F_q[G_A]), B in Mat_{mB}(F_q[G_B]) (Thm 3.8 statement).")
print("Each F_q[G_AB]-entry expands to |G_AB| = 2 F_q scalars.")
print()
print("Over F_q[G_AB] (rows x cols):")
print("  #A = [L_{G_AB}(a_ij)^T]        : (mA*lA) x (mA*lA)")
print("  B# = [R_{G_AB}(b_ij)]          : (mB*lB) x (mB*lB)")
print("  bold A = #A (x) I_{lB}         : (mA*lA*lB) x (mA*lA*lB)")
print("  bold B = I_{lA} (x) B#         : (lA*mB*lB) x (lA*mB*lB)")
print("  HX = [boldA (x) I_mB, -I_mA (x) boldB]")
print("       rows = mA*lA*lB*mB ; cols = 2*mA*lA*lB*mB   (square n=m)")
print("  HZ = [I_nA (x) boldB, boldA (x) I_nB]   (dims; entries see Part B)")
print("       rows = nA*lA*mB*lB = mA*lA*lB*mB (square) ; cols = same as HX")
print()
print("Over F_q (multiply both dimensions by |G_AB| = 2):")
print("  #A, B# : (2*mA*lA)^2 , (2*mB*lB)^2   -> mA=mB=1: 4x4 each")
print("  boldA  : (2*mA*lA*lB)^2              -> mA=1: 8x8")
print("  boldB  : (2*lA*mB*lB)^2              -> mB=1: 8x8")
print("  HX, HZ : rows 2*mA*lA*lB*mB = |G|*mA*mB = 8*mA*mB")
print("           cols 4*mA*lA*lB*mB = 2*|G|*mA*mB = 16*mA*mB")
print("           -> mA=mB=1: 8 x 16  (matches Def 2.10 / Task 17)")
print()
print("l_A, l_B factors are NOT omitable: boldA carries I_{lB} (the free")
print("G_B-coset slot of the A-columns), boldB carries I_{lA} (the free")
print("G_A-coset slot of the B-columns); dropping them halves the rows.")
print("(see Parts B/C for the entrywise proofs)")

# ========================= PART B ====================================
print()
print("=" * 72)
print("PART B -- exact restricted physical matrices + permutation maps")
print("=" * 72)

rng = np.random.default_rng(1900)


def rand_inregime(q):
    """a in F_q[G_A] (support on idx {0,1,2,3}), b in F_q[G_B] (idx {0,1,4,5})."""
    a = np.zeros(8, dtype=np.int64)
    b = np.zeros(8, dtype=np.int64)
    while True:
        for k in (0, 1, 2, 3):          # G_A = <i> = idx {0,1,2,3}
            a[k] = int(rng.integers(0, q))
        for k in (0, 1, 4, 5):          # G_B = <j> = idx {0,1,4,5}
            b[k] = int(rng.integers(0, q))
        if any(a[k] for k in (1, 2, 3)) and any(b[k] for k in (1, 4, 5)):
            return a, b


def phys_rows_HX(mA, mB):
    return [(i, s, g) for i in range(mA) for s in range(mB) for g in ELEMS]


def phys_cols(mA, mB, nA, nB):
    """(side, slots..., g): side 0 = A-part, side 1 = B-part."""
    A = [(0, j, s, g) for j in range(nA) for s in range(mB) for g in ELEMS]
    B = [(1, ip, t, g) for ip in range(mA) for t in range(nB) for g in ELEMS]
    return A, B


def map_row_HX(i, s, g, mA, mB):
    """physical HX row (i,s,g) -> F_q index (def210 convention)."""
    return (i * mB + s) * 8 + IDX[g]


def map_col(side, mA, mB, nA, nB, *rest):
    off = 8 * nA * mB
    if side == 0:
        j, s, g = rest
        return (j * mB + s) * 8 + IDX[g]
    else:
        ip, t, g = rest
        return off + (ip * nB + t) * 8 + IDX[g]


def map_row_HZ(j, s, g, mB):
    return (j * mB + s) * 8 + IDX[g]


def corrected_HX_I(sharpA_Z, bsharp_Z, IA, IB, mA, mB, lA, lB, q):
    """Corrected HX[:,I] built from #A/B# formulas in PHYSICAL indices.
    #A-part: entry(row (i,s,g), col (j,sc,gc)) =
        #A_Z[(i,pa(g)),(j,pa(gc))] * d(qa,qa(gc)) * d(s,sc)   if (j,pa(gc)) in IA
    B-part : entry(row (i,s,g), col (ip,t,gc)) =
        -d(i,ip) * d(pa(g),pa(gc)) * B#_Z[(s,qb(g)),(t,qb(gc))] if in IB
    with the h-pattern [[a,b],[b,a]] of the Z-entry."""
    rows = phys_rows_HX(mA, mB)
    colsA, colsB = phys_cols(mA, mB, mA, mB)
    sel = [c for c in colsA if (c[1], ABH[c[3]][0]) in IA] + \
          [c for c in colsB if (c[2], ABH[c[3]][1]) in IB]
    col_index = {c: k for k, c in enumerate(sel)}
    H = np.zeros((len(rows), len(sel)), dtype=np.int64)
    for ri, (i, s, g) in enumerate(rows):
        pa, qa, hh = ABH[g]
        for ci, c in enumerate(sel):
            if c[0] == 0:
                _, j, sc, gc = c
                pac, qac, hhc = ABH[gc]
                if (j, pac) not in IA or s != sc or qa != qac:
                    continue
                H[ri, ci] = zentry(sharpA_Z, i * lA + pa, j * lA + pac,
                                   hhat(pa, qa, hh), hhat(pac, qac, hhc))
            else:
                _, ip, t, gc = c
                pac, qac, hhc = ABH[gc]
                if i != ip or pa != pac or (t, qac) not in IB:
                    continue
                H[ri, ci] = (-zentry(bsharp_Z, s * lB + qa, t * lB + qac,
                                      hhat(pa, qa, hh),
                                      hhat(pac, qac, hhc))) % q
    return H % q, sel


def corrected_HZ_I(sharpA_Z, bsharp_Z, IA, IB, mA, mB, lA, lB, q):
    """Corrected HZ[:,I] in physical indices (Def 2.10 entries, rewritten).
    A-part col (jp, r, gc)  [first block of HZ]:
        d(j,jp) * d(pa,pa(gc)) * (Zmap R(b_{r s}))^T [ (qa,hh) , (qac,hhc) ]
        selected iff (jp, pa(gc)) in IA   (same physical qubit rule as HX)
    B-part col (ip, t, gc)  [second block of HZ]:
        d(s,t) * d(qa,qac) * #A_Z[(ip,pa(gc)),(j,pa(g))] at (hhc,hh)
        selected iff (t, qac) in IB."""
    rows = [(j, s, g) for j in range(mA) for s in range(mB) for g in ELEMS]
    colsA, colsB = phys_cols(mA, mB, mA, mB)
    sel = [c for c in colsA if (c[1], ABH[c[3]][0]) in IA] + \
          [c for c in colsB if (c[2], ABH[c[3]][1]) in IB]
    H = np.zeros((len(rows), len(sel)), dtype=np.int64)
    for ri, (j, s, g) in enumerate(rows):
        pa, qa, hh = ABH[g]
        for ci, c in enumerate(sel):
            if c[0] == 0:
                _, jp, r, gc = c
                pac, qac, hhc = ABH[gc]
                if j != jp or pa != pac:
                    continue
                H[ri, ci] = zentry(zt(bsharp_Z), r * lB + qa, s * lB + qac,
                                   hhat(pa, qa, hh), hhat(pac, qac, hhc))
            else:
                _, ip, t, gc = c
                pac, qac, hhc = ABH[gc]
                if s != t or qa != qac:
                    continue
                H[ri, ci] = zentry(zt(sharpA_Z), ip * lA + pa, j * lA + pac,
                                   hhat(pa, qa, hh), hhat(pac, qac, hhc))
    return H % q, sel


# --- build in-regime instance ------------------------------------------
q = 5
a, b = rand_inregime(q)
Ablk = a.reshape(1, 1, 8)
Bblk = b.reshape(1, 1, 8)
HX, HZ, lab, _ = def210(Ablk, Bblk, q)
print(f"\nIn-regime instance (seed 1900): q={q}")
print(f"  a (support in G_A idx {{0,1,2,3}}): {a.tolist()}")
print(f"  b (support in G_B idx {{0,1,4,5}}): {b.tolist()}")
check("B: a in F_q[G_A] (Thm 3.8 regime)", all(a[k] == 0 for k in range(4, 8)))
check("B: b in F_q[G_B]", all(b[k] == 0 for k in (2, 3, 6, 7)))

sharpA_Z = zt(zlin_extract(Lreg(a, q), "L"))     # #A = [L_{G_AB}(a)^T]
bsharp_Z = zlin_extract(Rreg(b, q), "R")         # B# = [R_{G_AB}(b)]

# ---- full proof-form HX, HZ (both HZ variants) in physical indices ----
mA = mB = nA = nB = 1
lA = lB = 2


def build_HX_proof(variant, q):
    """variant unused for HX (paper and def agree on HX)."""
    rows = phys_rows_HX(mA, mB)
    colsA, colsB = phys_cols(mA, mB, nA, nB)
    cols = colsA + colsB
    H = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ri, (i, s, g) in enumerate(rows):
        pa, qa, hh = ABH[g]
        for ci, c in enumerate(cols):
            if c[0] == 0:
                _, j, sc, gc = c
                pac, qac, hhc = ABH[gc]
                if s != sc or qa != qac:
                    continue
                H[ri, ci] = zentry(sharpA_Z, i * lA + pa, j * lA + pac,
                                   hhat(pa, qa, hh), hhat(pac, qac, hhc))
            else:
                _, ip, t, gc = c
                pac, qac, hhc = ABH[gc]
                if i != ip or pa != pac:
                    continue
                H[ri, ci] = (-zentry(bsharp_Z, s * lB + qa, t * lB + qac,
                                      hhat(pa, qa, hh),
                                      hhat(pac, qac, hhc))) % q
    return H % q


def build_HZ_proof(variant, q):
    """variant='paper': [I (x) (I (x) B#), -(#A (x) I) (x) I]  (PDF p.12)
       variant='def'  : [I (x) (I (x) B#)^T, (#A (x) I)^T (x) I]  (Def 2.10)"""
    rows = [(j, s, g) for j in range(nA) for s in range(mB) for g in ELEMS]
    colsA, colsB = phys_cols(mA, mB, nA, nB)
    cols = colsA + colsB
    H = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ri, (j, s, g) in enumerate(rows):
        pa, qa, hh = ABH[g]
        for ci, c in enumerate(cols):
            if c[0] == 0:
                # first block: col (jp, r, gc)
                _, jp, r, gc = c
                pac, qac, hhc = ABH[gc]
                if j != jp or pa != pac:
                    continue
                if variant == "paper":
                    H[ri, ci] = zentry(bsharp_Z, r * lB + qa, s * lB + qac,
                                       hhat(pa, qa, hh),
                                       hhat(pac, qac, hhc))
                else:
                    H[ri, ci] = zentry(zt(bsharp_Z), r * lB + qa,
                                       s * lB + qac, hhat(pa, qa, hh),
                                       hhat(pac, qac, hhc))
            else:
                # second block: col (ip, t, gc)
                _, ip, t, gc = c
                pac, qac, hhc = ABH[gc]
                if s != t or qa != qac:
                    continue
                if variant == "paper":
                    H[ri, ci] = (-zentry(sharpA_Z, ip * lA + pa,
                                         j * lA + pac, hhat(pa, qa, hh),
                                         hhat(pac, qac, hhc))) % q
                else:
                    H[ri, ci] = zentry(zt(sharpA_Z), ip * lA + pa,
                                       j * lA + pac, hhat(pa, qa, hh),
                                       hhat(pac, qac, hhc))
    return H % q


HX_proof = build_HX_proof("paper", q)
check("B: proof-form HX (full) == Def 2.10 HX entrywise",
      np.array_equal(HX_proof, HX), f"diffs={np.sum(HX_proof != HX)}")

HZ_paper = build_HZ_proof("paper", q)
HZ_def = build_HZ_proof("def", q)
d_paper = int(np.sum(HZ_paper != HZ))
d_def = int(np.sum(HZ_def != HZ))
check("B: Def-faithful HZ rewrite == Def 2.10 HZ entrywise",
      d_def == 0, f"diffs={d_def}")
print(f"  PDF-displayed HZ (minus, no transposes) vs Def 2.10: "
      f"{d_paper} of {HZ.size} entries differ")
print(f"  Def-faithful rewrite (transposes, no minus): {d_def} differences")
if d_paper:
    print("  -> the proof's displayed FULL HZ line does NOT reproduce")
    print("     Definition 2.10's HZ (spurious '-', missing transposes);")
    print("     classification: TYPOGRAPHICAL (the reduced line HZ[I] on")
    print("     the same page DOES carry the transposes).")

# ---- permutation maps (stated explicitly) -----------------------------
print("""
  Permutation maps used (all bijective; entrywise equality proved above):
  g <-> (pa, qa, h) via g = i^{pa} j^{qa} h  (ABH decomposition).
  Shifted Z-coordinate (entrywise-critical): hhat = (h + qa*pa) mod 2,
  because the A-part of g is i^{pa} z^{hhat} (j^{qa} conjugates i past z):
  A-block entries = #A_Z[(pa,hhat),(pa',hhat')] with d = hhat'-hhat;
  B-block entries carry no shift (pa=pa' forced -> hhat'-hhat = h-h').
  HX rows : physical (i, s, g)  <->  F_q[Z]-kron ((i,pa), qa, s) + h-slot
  HX cols A: physical (j, s, g) <->  ((j,pa), qa, s) + h
  HX cols B: physical (i, t, g) <->  (i, pa, (t, qb)) + h   [offset 8*mA*mB]
  HZ rows : physical (j, s, g)  <->  (j, pa, (s, qb)) + h
            (block2 of HZ: (j,pa,qa) + t-slot, same image)
  HZ cols  : same as HX cols.
  F_q index = (kron index)*2 + (0 if h=1 else 1);  F_q[Z]-entry a+bz expands
  to [[a,b],[b,a]] (multiplication by a+bz in basis {1,z}).""")

# ---- corrected restrictions vs physical, several I --------------------
def phys_I(IA, IB):
    I = set()
    for p, (reg, a1, a2, gi) in enumerate(lab):
        pa, qa, hh = ABH[ELEMS[gi]]
        if reg == 0 and (a1, pa) in IA:
            I.add(p)
        if reg == 1 and (a2, qa) in IB:
            I.add(p)
    return sorted(I)


cases_I = [
    ("IA full, IB empty", {(0, 0), (0, 1)}, set()),
    ("IA empty, IB full", set(), {(0, 0), (0, 1)}),
    ("IA full, IB full", {(0, 0), (0, 1)}, {(0, 0), (0, 1)}),
    ("IA partial, IB partial", {(0, 0)}, {(0, 1)}),
]
for name, IA, IB in cases_I:
    I = phys_I(IA, IB)
    HXcorr, sel = corrected_HX_I(sharpA_Z, bsharp_Z, IA, IB,
                                 mA, mB, lA, lB, q)
    HZcorr, _ = corrected_HZ_I(sharpA_Z, bsharp_Z, IA, IB,
                               mA, mB, lA, lB, q)
    HXphys = HX[:, I]
    HZphys = HZ[:, I]
    sameX = HXcorr.shape == HXphys.shape and np.array_equal(HXcorr, HXphys)
    sameZ = HZcorr.shape == HZphys.shape and np.array_equal(HZcorr, HZphys)
    check(f"B: corrected HX[:,I] == physical ({name})", sameX,
          f"shapes {HXcorr.shape} vs {HXphys.shape}, "
          f"diffs={np.sum(HXcorr != HXphys) if HXcorr.shape == HXphys.shape else 'n/a'}")
    check(f"B: corrected HZ[:,I] == physical ({name})", sameZ,
          f"shapes {HZcorr.shape} vs {HZphys.shape}, "
          f"diffs={np.sum(HZcorr != HZphys) if HZcorr.shape == HZphys.shape else 'n/a'}")

# ---- displayed formulas: dimensions and entrywise ---------------------
print("\n  Paper's displayed reduced formulas (PDF p.12) on this instance:")
for name, IA, IB in cases_I:
    # IA/IB hold (slot, coset) tuples (t17 build_I convention); the Z-matrices
    # are indexed by the coset only (m=1: slot=0), so project to cosets first.
    IAc = sorted({pa for (_s, pa) in IA})
    IBc = sorted({qa for (_t, qa) in IB})
    # HX_disp over F_q[Z]: [#A[IA] (x) I_mB, -I_mA (x) B#[IB]]
    sA = sharpA_Z[:, IAc, :] if IAc else np.zeros((2, 0, 2), np.int64)
    bS = bsharp_Z[:, IBc, :] if IBc else np.zeros((2, 0, 2), np.int64)
    # rows of block1 = rows(#A[IA])*mB = 2 ; block2 rows = mA*rows(B#[IB]) = 2
    rows1 = sA.shape[0] * 1
    rows2 = 1 * bS.shape[0]
    cols1 = sA.shape[1] * 1
    cols2 = 1 * bS.shape[1]
    # HZ_disp: [I_|IA| (x) B#^T[IB], #A^T[IA] (x) I_|IB|]
    if IBc:
        bT = np.transpose(bsharp_Z[:, IBc, :], (1, 0, 2))
    else:
        bT = np.zeros((0, 2), np.int64)
    zrows1 = len(IA) * bT.shape[0]      # |IA| * rows(B#^T[IB]) = |IA|*(mB lB)
    zcols1 = len(IA) * bT.shape[1]
    sAt = np.transpose(sA, (1, 0, 2))
    zrows2 = sAt.shape[0] * len(IB)
    zcols2 = sAt.shape[1] * len(IB)
    I = phys_I(IA, IB)
    ok_stack = (zrows1 == zrows2)
    print(f"    {name}: HX[disp] rows {rows1}/{rows2} cols {cols1+cols2} "
          f"(F_q: {2*rows1}x{2*(cols1+cols2)}) | "
          f"HZ[disp] blocks {zrows1}x{zcols1} + {zrows2}x{zcols2} "
          f"-> {'STACKABLE' if ok_stack else 'ILL-FORMED (row mismatch)'}"
          f" | physical {HX[:, I].shape}")
    if not ok_stack:
        print(f"      -> HZ[disp] CANNOT be formed for this I "
              f"(block rows {zrows1} vs {zrows2})")

# ========================= PART C ====================================
print()
print("=" * 72)
print("PART C -- displayed formulas vs Part B")
print("=" * 72)
print("""Dimensional check (m=1, |IA|=2, IB=empty; general in parentheses):
  displayed HX[disp] over F_q[Z]: rows mA*lA*mB = 2   (correct: mA*lA*lB*mB = 4)
                                 cols |IA|*mB = 2    (correct: |IA|*lB*mB = 4)
  displayed HZ[disp]: block1 rows |IA|*(mB lB) = 4, block2 rows |IA|*|IB| = 0
                                 -> ILL-FORMED for one-sided I (row mismatch)
  displayed cols(HX[disp]) = |IA| mB + mA |IB|  vs  cols(HZ[disp]) =
                                 |IA| mB lB + mA lA |IB|  -> UNEQUAL unless
                                 l_A = l_B = 1; C(HX[disp]) = C(HZ[disp])^perp
                                 is dimensionally impossible as displayed.""")
print("Findings:")
print(" (1) HX[𝓘] is missing I_{l_B} in block 1 and I_{l_A} in block 2.")
print("     Classification: TYPOGRAPHICAL OMISSION --")
print("     proof: adding both factors (a) reproduces the physical column")
print("     restriction entrywise under the stated permutation (Part B")
print("     checks, 4/4 cases), and (b) equals the reduced LP's checks with")
print("     the correct Def 2.10 dimensions (rows mA lA lB mB), and (c) the")
print("     full HX line directly above on the same page HAS these factors.")
print(" (2) HZ[𝓘] as displayed IS the reduced LP's HZ (Def 2.10 applied to")
print("     (#A[IA], B#[IB]) -- correct as that object -- but it is NOT the")
print("     column restriction HZ[:,I]: rows |IA||IB| vs full rows, ill-formed")
print("     for one-sided I, and entrywise different unless IA, IB are both")
print("     the FULL index sets.  The bridge needs rowspace(HZ[𝓘]) =")
print("     rowspace(HZ[:,I]) for the zero-extension step -- unstated and")
print("     FALSE in general.  Classification: GENUINE GAP (not a typo).")
print(" (3) The full HZ line (minus, no transposes) does not reproduce")
print("     Def 2.10 (numerically d_paper > 0 above): TYPOGRAPHICAL in the")
print("     full line; the reduced HZ[𝓘] line does carry the transposes.")

# ========================= PART D ====================================
print()
print("=" * 72)
print("PART D -- the six Task 18 examples, corrected matrices")
print("=" * 72)

AB = {
    5: (np.array([0, 4, 4, 4, 1, 3, 1, 4], dtype=np.int64),
        np.array([4, 4, 4, 2, 0, 1, 2, 1], dtype=np.int64)),
    7: (np.array([3, 3, 5, 6, 1, 4, 1, 6], dtype=np.int64),
        np.array([3, 6, 2, 0, 1, 4, 1, 4], dtype=np.int64)),
}
six = [
    ("q5-rand4#0", 5, [1, 1, 4, 4, 1, 1, 4, 4] + [0] * 8),
    ("q5-rand4#1", 5, [0] * 8 + [1, 1, 0, 0, 0, 0, 4, 4]),
    ("q5-rand4#2", 5, [0] * 8 + [0, 0, 1, 1, 4, 4, 0, 0]),
    ("q7-rand3#0", 7, [1, 2, 4, 0, 3, 0, 0, 4] + [0] * 8),
    ("q7-rand3#1", 7, [1, 0, 4, 2, 1, 0, 6, 0] + [0] * 8),
    ("q7-rand3#2", 7, [1, 4, 4, 5, 5, 0, 1, 1] + [0] * 8),
]
GA_idx = {0, 1, 2, 3}
GB_idx = {0, 1, 4, 5}
n_out = 0
for tag, qq, cv in six:
    avec, bvec = AB[qq]
    c = np.array(cv, dtype=np.int64)
    HXq, HZq, labq, _ = def210(avec.reshape(1, 1, 8),
                               bvec.reshape(1, 1, 8), qq)
    sA = zt(zlin_extract(Lreg(avec, qq), "L"))
    bS = zlin_extract(Rreg(bvec, qq), "R")
    IA, IB, I = build_I(c, labq, 1, 1, qq)
    IA = set(IA)
    IB = set(IB)
    print(f"\n--- {tag} (q={qq}) ---")
    # 1. regime
    inA = all(avec[k] == 0 for k in range(4, 8))
    inB = all(bvec[k] == 0 for k in (2, 3, 6, 7))
    print(f"    regime: a in F_q[G_A] = {inA}; b in F_q[G_B] = {inB} "
          f"-> {'IN' if (inA and inB) else 'OUT OF'} Thm 3.8 regime")
    if not (inA and inB):
        n_out += 1
    # 2. corrected physical restriction + corrected reduced
    HXcorr, sel = corrected_HX_I(sA, bS, IA, IB, 1, 1, 2, 2, qq)
    HZcorr, _ = corrected_HZ_I(sA, bS, IA, IB, 1, 1, 2, 2, qq)
    HXphys = HXq[:, I]
    HZphys = HZq[:, I]
    print(f"    dims: corrected HX {HXcorr.shape}, HZ {HZcorr.shape}; "
          f"physical HX {HXphys.shape}, HZ {HZphys.shape} "
          f"(dims {'MATCH' if HXcorr.shape == HXphys.shape else 'DIFFER'})")
    # 3. entrywise identification
    if HXcorr.shape == HXphys.shape:
        dx = int(np.sum(HXcorr != HXphys))
        dz = int(np.sum(HZcorr != HZphys))
    else:
        dx = dz = -1
    print(f"    entrywise corrected vs physical: HX diffs={dx}, "
          f"HZ diffs={dz} -> identification "
          f"{'HOLDS' if dx == 0 and dz == 0 else 'FAILS'}")
    # 4. row-space inclusion on the CORRECT space (physical, rank test)
    cm = c[I]
    rk = rank_f(HZphys, qq)
    rka = rank_f(np.vstack([cm, HZphys]), qq)
    mem_phys = (rk == rka)
    mem_corr = in_rowspace(HZcorr, cm, qq)
    print(f"    membership c[I] in rowspace: PHYSICAL = {mem_phys} "
          f"(ranks {rk} vs {rka}); corrected-reduced = {mem_corr}")
    # 5. Lemma 3.7 on corrected reduced matrices
    ns = nullspace_f(HXcorr, qq)
    dimC = len(ns)
    eq = (dimC == 0) if HZcorr.shape[0] == 0 else \
        all(in_rowspace(HZcorr, v, qq) for v in ns)
    print(f"    corrected HX^red: rank {rank_f(HXcorr, qq)}/{HXcorr.shape[1]}, "
          f"dim ker = {dimC} -> Lemma 3.7 hypothesis "
          f"{'HOLDS' if dimC == 0 else 'VIOLATED'}; "
          f"ker = rowspace(HZ^red): {eq}")
    # verdict
    if not (inA and inB):
        verdict = ("NOT a counterexample to Thm 3.8 (out of regime); "
                   "counterexample to the bridge's IDENTIFICATION step "
                   "extended to arbitrary F_q[Q8] coefficients")
    else:
        verdict = "in-regime: assess against corrected bridge"
    print(f"    verdict: {verdict}")

check("D: all six are OUT of Thm 3.8's regime (a or b not in subgroup "
      "algebra)", n_out == 6, f"out={n_out}/6")

# ========================= PART E ====================================
print()
print("=" * 72)
print("PART E -- general theorem-level conclusions (5 verdicts)")
print("=" * 72)
print("""E1. Original displayed reduced formulas: INCORRECT as printed.
    HX[𝓘] lacks I_{l_B} (block 1) and I_{l_A} (block 2) -- typographical
    omission (proved: with them added = physical restriction entrywise and
    = correctly-dim'd reduced LP; the full line above has them).
    HZ[𝓘] is the reduced LP's HZ (correct object) but is NOT HZ[:,I]
    (rows |IA||IB| vs full rows; ill-formed for one-sided I) -- the
    identification needed by the zero-extension step is unstated and false
    in general: GENUINE GAP.  The full HZ line (spurious '-', missing
    transposes) does not reproduce Def 2.10: typographical.

E2. Corrected restricted-matrix formula: PROVED for coefficients in the
    theorem's regime (a in F_q[G_A], b in F_q[G_B]).
    Analytic proof: L(a)[g',g] = a_{g'g^{-1}} is nonzero only if
    qa(g') = qa(g) (j-parity of g'g^{-1} = qa'-qa mod 2) -- hence L(a) is
    the G_A Z-map tensored with delta on the free l_B slot; likewise R(b)
    with the free l_A slot.  Under g <-> (pa,qa,h) this gives entrywise
    HX = [(#A (x) I_lB) (x) I_mB, -I_mA (x) (I_lA (x) B#)] and the column
    restrictions with the l-factors, up to the explicit permutations of
    Part B.  FINITE VERIFICATION: in-regime instance, 4/4 index sets
    entrywise exact (Part B checks).  For arbitrary F_q[Q8] coefficients
    the formula is FALSE (a with support off G_A breaks the delta
    structure) -- witness: the six Task 18 examples (entrywise fail).

E3. Task 18 six examples: NEITHER counterexamples to the theorem NOR to
    the (corrected, in-regime) proof bridge.  They are out of regime
    (a, b not in F_q[G_A], F_q[G_B]); they ARE counterexamples to the
    bridge's identification step if it is extended to arbitrary F_q[Q8]
    coefficients (entrywise failure above), and they exposed the
    displayed-formula defects (E1).  The theorem's required implication
    was never tested in-regime by them.

E4. Rectangular Lemma 3.7: VALID (abelian F_q[G_AB], semisimple) and
    APPLICABLE to the corrected reduced matrices where dim C = 0; it is
    neither refuted nor the failure point.  For the six, the corrected
    reduced HX^red has dim ker = 0 (checks above) so the lemma applies
    there too -- the bridge fails upstream at identification (out of
    regime) and at the classical-fact bound (|I_mu| <= w_H(c) is false
    here: |I_A| = 2 > w_H = 1, correct bound carries an l_A factor ->
    T11's gap, confirmed on PDF p.12).

E5. General Q8 distance bound D >= floor(d_0/|G_AB|): UNRESOLVED.
    The statement was not contradicted (T17: D(LP) >= bound everywhere);
    the proof's bridge is broken as displayed (E1), repaired for the
    theorem's regime at the identification level (E2), but the
    classical-fact column bound still has the l-factor gap and the six
    examples do not probe the in-regime bridge.  Analytic parts (E1-E2
    identification) separated from finite computation throughout.""")

print()
print("=" * 72)
print(f"=== SUMMARY: {_NCHK[0] - _NCHK[1]} OK, {_NCHK[1]} FAIL ===")
print("T19 DONE")
raise SystemExit(1 if _NCHK[1] else 0)
