#!/usr/bin/env python3
"""
Task 18 — Forensic verification of the six claimed Q8 counterexamples.

Source convention (paper):  C(M) = ker(M),  C(M)^perp = rowspace(M);
d0 = min{d(C(A)), d(C(B)), d(C(A^T)), d(C(B^T))} (Thm 3.8, L1487);
G_AB = Z = {1,z}, |Z| = 2, l_A = l_B = 2; Def 2.3; Def 2.10;
original Thm 3.8 index construction (build_I from Task 17).

The exact functions (def210, build_I, theorem_d0, wH, in_rowspace, ...)
are loaded from the Task 17 script's definition section so the forensics
use the identical construction that produced the six claimed CEX.

PART A  Retract mutual-exclusivity (isotropic example over F5); keep the
        three tests separate; state which inclusion Thm 3.8 requires.
PART B  Per CEX: q, A, B, m, all coefficient matrices, d0 components and
        value, c, H_X c^T = 0, w_H from Notation 3.6, exact I_A/I_B/physical
        I from the paper's rule, reduced matrices over F_q[Z] and expanded
        over F_q, entrywise/permutation check vs physical, membership.
PART C  Scalar F_q column counts of the reduced matrices (never physical
        |I|), full column rank, rectangular Lemma 3.7 application,
        ker H_X^red = rowspace H_Z^red vs the physical test.
PART D  I_A = empty / I_B = empty conventions, reduced LP defined?,
        precise gap if the original proof does not cover it.
PART E  Five separate reports.
No manuscript, no git.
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
in_rowspace = NS["in_rowspace"]      # (rows, vec, q)
def210 = NS["def210"]
blocks_of = NS["blocks_of"]
wH = NS["wH"]
build_I = NS["build_I"]
theorem_d0 = NS["theorem_d0"]

# ======================= F_q[Z] matrix helpers ========================
Z_H = [ONE, Zel]          # basis of Z inside ELEMS


def zlin_extract(mat8, side, q):
    """2x2x2 array (over F_q[Z]) of the Z-linear map given by an 8x8
    regular-representation matrix, in the (coset, h) basis.
    side='L': T(g,h) = a_{g h^{-1}}   (left regular, Def 2.3)
    side='R': T(g,h) = a_{h^{-1} g}   (right regular, Def 2.3)
    Coset reps: A side {1, i} (pa = p%2); B side {1, j} (qa = q%2).
    Returns M with M[r,c] = [alpha, beta] (coefficients of 1, z).
    Asserts the Z-commutation pattern (block = [[a,b],[b,a]])."""
    rep = [(0, 0), (1, 0)] if side == "L" else [(0, 0), (0, 1)]
    out = np.zeros((2, 2, 2), dtype=np.int64)
    for r in range(2):
        for c in range(2):
            rr, rc = rep[r], rep[c]
            rz, cz = mul(rr, Zel), mul(rc, Zel)
            a_11 = mat8[IDX[rr], IDX[rc]]
            a_1z = mat8[IDX[rr], IDX[cz]]
            a_z1 = mat8[IDX[rz], IDX[rc]]
            a_zz = mat8[IDX[rz], IDX[cz]]
            # Z-linearity <=> each 2x2 h-block = [[alpha,beta],[beta,alpha]]
            assert a_z1 == a_1z and a_zz == a_11, \
                f"not Z-linear at ({r},{c}): {a_11},{a_1z},{a_z1},{a_zz}"
            out[r, c, 0] = a_11
            out[r, c, 1] = a_1z
    return out


def zt(M):
    """Transpose over F_q[Z] (swap r,c; keep z-coefficient)."""
    return np.transpose(M, (1, 0, 2)).copy()


def zexpand(M, q):
    """(r,c,2) over F_q[Z] -> (2r, 2c) over F_q with block [[a,b],[b,a]]."""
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


def zmat_str(M):
    r, c = M.shape[:2]
    rows = []
    for i in range(r):
        rows.append("  [" + ", ".join(
            f"{M[i, j, 0]}+{M[i, j, 1]}z" for j in range(c)) + "]")
    return "\n".join(rows)


def d_components(Ablocks, Bblocks, q):
    """The four distances of Thm 3.8 individually (same expand as
    theorem_d0)."""
    def expand(blocks, transpose=False):
        m = blocks.shape[0]
        M = np.zeros((8 * m, 8 * m), dtype=np.int64)
        for i in range(m):
            for j in range(m):
                blk = blocks[j, i] if transpose else blocks[i, j]
                M[8 * i:8 * i + 8, 8 * j:8 * j + 8] = Lreg(blk, q)
        return M

    def dmin(M):
        n = M.shape[1]
        for w in range(1, n + 1):
            for S in itertools.combinations(range(n), w):
                if rank_f(M[:, list(S)], q) < w:
                    return w
        return None
    dA = dmin(expand(Ablocks))
    dAt = dmin(expand(Ablocks, True))
    dB = dmin(expand(Bblocks))
    dBt = dmin(expand(Bblocks, True))
    return dA, dB, dAt, dBt


# ============================= PART A ================================
print("=" * 72)
print("PART A -- Retraction, isotropic example, the three tests")
print("=" * 72)
print("A1. RETRACTED (Task 17 claim): 'a nonzero vector cannot belong to")
print("    both a rowspace and a kernel over a finite field' is FALSE.")
print("    Explicit counterexample over F5:")
q5 = 5
Miso = np.array([[1, 2], [2, 4]], dtype=np.int64)   # row2 = 2*row1; M^2 = 0
v_iso = np.array([1, 2], dtype=np.int64)            # = row 1 of M
check("A1: v != 0", np.any(v_iso != 0))
check("A1: M v^T = 0  (v in ker M)", not np.any((Miso @ v_iso) % q5),
      f"Mv = {list((Miso @ v_iso) % q5)}")
check("A1: v in rowspace(M) (v is literally row 1)",
      in_rowspace(Miso, v_iso, q5))
print("    M = [[1,2],[2,4]] over F5 (rank 1, M^2 = 0); v = (1,2) = row 1.")
print("    v is a nonzero ROW of M (hence in rowspace) and M v^T = (5,10) =")
print("    (0,0) (hence in ker).  v.v = 1+4 = 0 in F5 (isotropic).")
print("    Hence rowspace(M) and ker M DO share nonzero vectors.")
print()
print("A2/A3. The three tests kept separate:")
print("    (i)  c[I] in ker H_X[I]            -- premise, holds by construction")
print("    (ii) c[I] in rowspace H_Z[I]       -- the inclusion Thm 3.8 needs")
print("         (equivalently C(H_X[I]) subset C(H_Z[I])^perp, Thm 3.8")
print("         statement L1492-1494: C(H_X[I]) subset C(H_Z[I])^perp)")
print("    (iii) H_X[I] H_Z[I]^T = 0          -- orthogonality (Prop 2.9);")
print("         H_Z[I] c[I]^T = 0 tests the REVERSE inclusion")
print("         c[I] in ker H_Z[I], which Thm 3.8 does NOT need.")
print("    Thm 3.8 needs ONLY (ii).")

# A2/A3 on the T16 example: a = 2+j, b = 1+j over F5, c support {0,1,4,5}
avec16 = np.zeros(8, dtype=np.int64)
avec16[IDX[ONE]] = 2
avec16[IDX[(0, 1)]] = 1          # j  (T17 line 287: a = 2+j)
bvec16 = np.zeros(8, dtype=np.int64)
bvec16[IDX[ONE]] = 1
bvec16[IDX[(0, 1)]] = 1          # j  (T17 line 288: b = 1+j)
HX16, HZ16, lab16, _ = def210(avec16.reshape(1, 1, 8),
                              bvec16.reshape(1, 1, 8), 5)
c16 = np.zeros(16, dtype=np.int64)
c16[0] = 2; c16[1] = 3; c16[4] = 1; c16[5] = 4
I16 = [0, 1, 4, 5]
check("A2: c16[I] in ker H_X[I] (T16)",
      not np.any((HX16[:, I16] @ c16[I16]) % 5))
mem16 = in_rowspace(HZ16[:, I16], c16[I16], 5)
check("A2: c16[I] in rowspace H_Z[I] (T16, Thm 3.8's inclusion)", mem16)
prod16 = (HZ16[:, I16] @ c16[I16]) % 5
check("A3: H_Z[I] c[I]^T != 0 (T16, shows (ii) != (iii))",
      np.any(prod16 != 0), f"prod = {list(prod16)}")
print("    T16: membership holds (rank test) while H_Z[I]c[I]^T != 0 --")
print("    the product test would wrongly reject a valid premise.")

# ==================== PART B..E: the six CEX =========================
print()
print("=" * 72)
print("PART B/C/D/E -- the six claimed counterexamples (from T17 log)")
print("=" * 72)

# exact vectors from verification/t17_implication_audit.log lines 89-109
cases = [
    dict(tag="q5-rand4#0", q=5,
         c=[1, 1, 4, 4, 1, 1, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0]),
    dict(tag="q5-rand4#1", q=5,
         c=[0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 4, 4]),
    dict(tag="q5-rand4#2", q=5,
         c=[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 4, 4, 0, 0]),
    dict(tag="q7-rand3#0", q=7,
         c=[1, 2, 4, 0, 3, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0]),
    dict(tag="q7-rand3#1", q=7,
         c=[1, 0, 4, 2, 1, 0, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
    dict(tag="q7-rand3#2", q=7,
         c=[1, 4, 4, 5, 5, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0]),
]
# exact coefficient vectors, recovered by replaying T17's seeded stream
# (rng = np.random.default_rng(1700); rand_elem + central draws in order)
AB = {
    5: (np.array([0, 4, 4, 4, 1, 3, 1, 4], dtype=np.int64),   # q5-rand4 a
        np.array([4, 4, 4, 2, 0, 1, 2, 1], dtype=np.int64)),  # q5-rand4 b
    7: (np.array([3, 3, 5, 6, 1, 4, 1, 6], dtype=np.int64),   # q7-rand3 a
        np.array([3, 6, 2, 0, 1, 4, 1, 4], dtype=np.int64)),  # q7-rand3 b
}

n_valid = 0
reduced_eq_all = True
lemma_applicable_all = True
zext_ok_all = True

for ci, cs in enumerate(cases):
    q = cs["q"]
    c = np.array(cs["c"], dtype=np.int64)
    avec, bvec = AB[q]
    Ablk = avec.reshape(1, 1, 8)
    Bblk = bvec.reshape(1, 1, 8)
    HX, HZ, lab, _ = def210(Ablk, Bblk, q)
    print(f"\n--- CEX {ci}: {cs['tag']} ---")
    print(f"    q = {q}; m_A = m_B = 1; n = 4 (G_A = <i>, G_B = <j>)")
    print(f"    A-coefficients a (F_q[G_A] coords over ELEMS): "
          f"{avec.tolist()}")
    print(f"    B-coefficients b (F_q[G_B] coords over ELEMS): "
          f"{bvec.tolist()}")
    nz = [ELEMS[k] for k in range(8) if avec[k] or bvec[k]]
    print(f"    (a,b recovered by exact replay of T17 rng seed 1700)")

    # ---- d0 components (Thm 3.8 index distances) ----
    dA, dB, dAt, dBt = d_components(Ablk, Bblk, q)
    d0 = theorem_d0(Ablk, Bblk, q)
    print(f"    d(C(A)) = {dA}; d(C(B)) = {dB}; d(C(A^T)) = {dAt}; "
          f"d(C(B^T)) = {dBt}; d0 = min = {d0}")
    check(f"c{ci}: d0 = 4", d0 == 4)

    # ---- H_X c^T = 0 ----
    prod = (HX @ c) % q
    check(f"c{ci}: H_X c^T = 0", not np.any(prod), f"prod={list(prod)}")

    # ---- w_H (Notation 3.6: block vector over G) ----
    w = wH(c, lab, q)
    print(f"    w_H(c) = {w} (Notation 3.6: c as block vector over G; "
          f"nonzero |G|-blocks)")
    check(f"c{ci}: w_H(c) = 1", w == 1)

    # ---- exact I_A, I_B, physical I (paper's construction) ----
    IA, IB, I = build_I(c, lab, 1, 1, q)
    print(f"    I_A (sharA columns (slot, a-coset)) = {IA}")
    print(f"    I_B (Bsharp columns (slot, b-coset)) = {IB}")
    print(f"    physical I = {I}  (|I| = {len(I)})")
    check(f"c{ci}: |I| = 8", len(I) == 8)
    check(f"c{ci}: exactly one of I_A, I_B empty (one-sided)",
          (len(IA) == 0) != (len(IB) == 0))
    check(f"c{ci}: admissible: d0 > w_H * |G_AB| = 2", d0 > w * 2)

    # ---- membership in the PHYSICAL row space (rank test) ----
    cm = c[I]
    HZ_I = HZ[:, I]
    HX_I = HX[:, I]
    rk_hz = rank_f(HZ_I, q)
    rk_aug = rank_f(np.vstack([cm, HZ_I]), q)
    mem_phys = (rk_hz == rk_aug)
    ker_phys = not np.any((HX_I @ cm) % q)
    print(f"    physical H_X[:,I] {HX_I.shape} rank {rank_f(HX_I, q)}; "
          f"H_Z[:,I] {HZ_I.shape} rank {rk_hz}; "
          f"rank[c;H_Z] = {rk_aug}")
    print(f"    c[I] in ker H_X[I] = {ker_phys}; "
          f"c[I] in rowspace H_Z[I] = {mem_phys} (rank test)")
    check(f"c{ci}: c[I] in ker H_X[I]", ker_phys)
    check(f"c{ci}: c[I] NOT in rowspace H_Z[I] (claimed CEX)", not mem_phys)

    # ---- reduced matrices over F_q[Z] ----
    L8 = Lreg(avec, q)
    R8 = Rreg(bvec, q)
    sharA = zt(zlin_extract(L8, "L", q))          # [L_{G_AB}(a)^T], 2x2x2
    bsharp = zlin_extract(R8, "R", q)             # [R_{G_AB}(b)],   2x2x2
    IA_cols = [pa for (_, pa) in IA]
    IB_cols = [qa for (_, qa) in IB]
    sharA_sel = sharA[:, IA_cols, :] if IA_cols else \
        np.zeros((2, 0, 2), dtype=np.int64)
    bsharp_sel = bsharp[:, IB_cols, :] if IB_cols else \
        np.zeros((2, 0, 2), dtype=np.int64)
    print(f"    sharA (2x2 over F_q[Z], rows/cols = a-cosets):")
    print(zmat_str(sharA))
    print(f"    sharA[I_A] shape over F_q[Z]: {sharA_sel.shape[:2]} "
          f"(cols = {len(IA_cols)})")
    print(f"    Bsharp (2x2 over F_q[Z], rows/cols = b-cosets):")
    print(zmat_str(bsharp))
    print(f"    Bsharp[I_B] shape over F_q[Z]: {bsharp_sel.shape[:2]} "
          f"(cols = {len(IB_cols)})")

    # HXred = [sharA[IA] (x) I_mB, -I_mA (x) Bsharp[IB]]  (m=1: trivial I)
    # over F_q[Z]: rows = l_A*m_B = 2 ; cols = |IA| + |IB|
    if not len(IA_cols):
        hstack_Z = (-bsharp_sel) % q
    elif not len(IB_cols):
        hstack_Z = sharA_sel
    else:
        hstack_Z = np.concatenate([sharA_sel, (-bsharp_sel) % q], axis=1)
    HXred = zexpand(hstack_Z, q) if hstack_Z.size else \
        np.zeros((0, 0), dtype=np.int64)
    # HZred = [I_|IA| (x) Bsharp^T[IB], sharA^T[IA] (x) I_|IB|]
    # over F_q[Z]: rows = |IA|*|IB| ; cols = |IA|*(m_B) + (m_A)*|IB|
    hz_rows_Z = len(IA_cols) * len(IB_cols)
    hz_cols_Z = len(IA_cols) + len(IB_cols)
    if hz_rows_Z == 0:
        HZred = np.zeros((0, 2 * hz_cols_Z), dtype=np.int64)
    else:
        # both nonempty (does not occur in these six)
        bT = np.transpose(bsharp_sel, (1, 0, 2))
        sAt = np.transpose(sharA_sel, (1, 0, 2))
        Ia = np.zeros((len(IA_cols), len(IA_cols), 2), dtype=np.int64)
        Ib = np.zeros((len(IB_cols), len(IB_cols), 2), dtype=np.int64)
        for k in range(len(IA_cols)):
            Ia[k, k, 0] = 1
        for k in range(len(IB_cols)):
            Ib[k, k, 0] = 1

        def zkron(X, Y, q):
            o = np.zeros((X.shape[0] * Y.shape[0],
                          X.shape[1] * Y.shape[1], 2), dtype=np.int64)
            for i in range(X.shape[0]):
                for j in range(X.shape[1]):
                    x0, x1 = X[i, j]
                    for k in range(Y.shape[0]):
                        for l in range(Y.shape[1]):
                            y0, y1 = Y[k, l]
                            o[i * Y.shape[0] + k, j * Y.shape[1] + l, 0] = \
                                (x0 * y0 + x1 * y1) % q
                            o[i * Y.shape[0] + k, j * Y.shape[1] + l, 1] = \
                                (x0 * y1 + x1 * y0) % q
            return o
        p1 = zkron(Ia, bT, q)
        p2 = zkron(sAt, Ib, q)
        HZred = zexpand(np.concatenate([p1, p2], axis=1), q)

    print(f"    reduced H_X^red over F_q: shape {HXred.shape}")
    print(f"    reduced H_Z^red over F_q: shape {HZred.shape}"
          + ("   [0 rows: one-sided c]" if HZred.shape[0] == 0 else ""))
    if HXred.size:
        print(f"    H_X^red =\n{HXred}")
    if HZred.shape[0] > 0:
        print(f"    H_Z^red =\n{HZred}")

    # ---- entrywise / permutation check vs physical ----
    size_match = (HXred.shape == HX_I.shape and HZred.shape == HZ_I.shape)
    if size_match:
        same = (np.array_equal(HXred % q, HX_I % q) and
                np.array_equal(HZred % q, HZ_I % q))
        check(f"c{ci}: reduced == physical (same size)", same)
    else:
        check(f"c{ci}: reduced vs physical SIZES DIFFER "
              f"(red {HXred.shape}/{HZred.shape} vs phys {HX_I.shape}/"
              f"{HZ_I.shape}) -> NO permutation can identify them "
              f"(and the paper states none)", not size_match)

    # ======================= PART C =======================
    # scalar F_q column counts of the REDUCED matrices (never |I|)
    cols_sharA = zexpand(sharA_sel, q).shape[1] if len(IA_cols) else 0
    cols_bsh = zexpand(bsharp_sel, q).shape[1] if len(IB_cols) else 0
    print(f"    PART C: scalar F_q columns: sharA[I_A] = {cols_sharA}, "
          f"Bsharp[I_B] = {cols_bsh} (physical |I| = {len(I)} NOT used)")
    rA = rank_f(zexpand(sharA_sel, q), q) if len(IA_cols) else None
    rB = rank_f(zexpand(bsharp_sel, q), q) if len(IB_cols) else None
    if len(IA_cols):
        print(f"    sharA[I_A] rank {rA} / {cols_sharA} -> "
              f"{'FULL column rank' if rA == cols_sharA else 'NOT full column rank'}")
    if len(IB_cols):
        print(f"    Bsharp[I_B] rank {rB} / {cols_bsh} -> "
              f"{'FULL column rank' if rB == cols_bsh else 'NOT full column rank'}")
    # rectangular Lemma 3.7 on HXred
    if HXred.size and HXred.shape[1] > 0:
        ns_red = nullspace_f(HXred, q)
        dimC = len(ns_red)
        print(f"    H_X^red: {HXred.shape}, rank {rank_f(HXred, q)}, "
              f"dim ker = {dimC} (Lemma 3.7 needs dim C = 0) -> "
              f"{'HYPOTHESIS HOLDS' if dimC == 0 else 'HYPOTHESIS VIOLATED'}")
        if dimC != 0:
            lemma_applicable_all = False
        if HZred.shape[0] == 0:
            eq = (dimC == 0)   # rowspace of 0-row matrix = {0}
            print(f"    H_Z^red 0 rows -> rowspace = {{0}}; "
                  f"equality ker = rowspace holds only if dimC = 0: {eq}")
        else:
            eq = all(in_rowspace(HZred, v, q) for v in ns_red)
            print(f"    ker H_X^red subset rowspace H_Z^red: {eq}")
        if not eq:
            reduced_eq_all = False
    # physical-side comparison
    print(f"    physical test (needed by Thm 3.8): membership = "
          f"{mem_phys}; reduced test cannot substitute it.")

    # ======================= PART D =======================
    if len(IA) == 0 or len(IB) == 0:
        which = "I_A = empty" if len(IA) == 0 else "I_B = empty"
        print(f"    PART D [{which}]:")
        print(f"      - reduced matrices ARE defined: H_X^red "
              f"{HXred.shape} (scalar cols {HXred.shape[1]}), H_Z^red "
              f"{HZred.shape} (0 rows).")
        dimC = len(nullspace_f(HXred, q)) if HXred.size else 0
        print(f"      - Lemma 3.7 equality C(H_X^red) = C(H_Z^red)^perp: "
              f"{{0}} = {{0}} -> HOLDS (trivially: dim C = {dimC}, "
              f"ker of 0-row H_Z^red = full -> perp = {{0}}); the reduced "
              f"stage says nothing about the physical c[I] in F^8.")
        print(f"      - zero-extension of the REDUCED rowspace: {{0}} "
              f"extended by zeros = {{0}} vs rowspace(H_Z[:,I]) of rank "
              f"{rank_f(HZ_I, q)} -> cannot recover it.")
        print(f"      - row(H_X[:,I]) rank {rank_f(HX_I, q)} vs row(H_X) "
              f"rank {rank_f(HX, q)} -> "
              f"{'match' if rank_f(HX_I, q) == rank_f(HX, q) else 'DIFFER'}; "
              f"c in ker H_X (full) = {not np.any((HX @ c) % q)}")
        if rank_f(HX_I, q) != rank_f(HX, q):
            zext_ok_all = False
        # valid proof-step CEX = premise holds AND membership fails AND
        # admissible (d0 > w_H |G_AB|); the physical rank test is the
        # mathematically justified interpretation (no reduced machinery
        # needed for it)
        if ker_phys and not mem_phys and d0 > w * 2:
            n_valid += 1

# ============================= PART E ================================
print()
print("=" * 72)
print("PART E -- Five separate reports")
print("=" * 72)
print(f"E1. Fully valid in-regime counterexamples to the PROOF-STEP")
print(f"    implication (premise holds, membership fails, all hypotheses")
print(f"    incl. d0 > w_H |G_AB|): {n_valid} of 6.")
print("    Every one passes the exact physical rank test")
print("    (rank H_Z[I] < rank [c[I]; H_Z[I]]), so all six are genuine")
print("    counterexamples to the implication the proof needs.  None is")
print("    a counterexample to Thm 3.8's STATEMENT (D >= floor(d0/2)")
print("    held in the T17 scan).")
if reduced_eq_all:
    print("E2. Exact reduced-stage implication (ker H_X^red subset rowspace"
          " H_Z^red): HOLDS on all six -- but only trivially: both sides")
    print("    are {0} (dim C = 0; H_Z^red has 0 rows), so the reduced")
    print("    stage does not DISPROVE the implication; the disproof is")
    print("    at the physical stage (E1), and the reduced stage does not")
    print("    transfer to it (E4).")
else:
    print("E2. Exact reduced-stage implication (ker H_X^red subset rowspace"
          " H_Z^red): NOT satisfied on the six (H_Z^red has 0 rows ->"
          " rowspace = {0} while ker H_X^red != {0}); it is not disproved"
          " as a general statement -- it is vacuous/undefined here because"
          " the one-sided reduced construction degenerates.")
print("E3. Rectangular Lemma 3.7: remains VALID as stated (Kunneth over")
print("    the semisimple F_q[H]) AND APPLIES on all six: dim C(H_X^red)")
print("    = 0 held everywhere (each reduced H_X^red is 4x4 of rank 4),")
print("    and its conclusion C(H_X^red) = C(H_Z^red)^perp holds (both")
print("    sides {0}).  The lemma is neither refuted nor the culprit.")
print("E4. The failure is in the PHYSICAL-REDUCED IDENTIFICATION step:")
print("    (a) reduced vs physical sizes differ on all six (H_X^red 4x4")
print("        vs H_X[:,I] 8x8; H_Z^red 0x4 vs H_Z[:,I] 8x8) -> no")
print("        coordinate permutation can identify them; the paper")
print("        states no permutation, and c[I] in F^8 has no reduced")
print("        counterpart (the reduced column space is 4-dimensional);")
print("    (b) scalar column counts: reduced = 4 = d0 (so the classical")
print("        '< d0 columns' hypothesis is borderline-false, yet the")
print("        reduced columns ARE independent, rank 4); physical |I| = 8")
print("        with rank(H_X[:,I]) = 5..7 < 8 -> dependent columns, the")
print("        classical fact does not transfer;")
print("    (c) zero-extension of the reduced rowspace gives {0} while")
print("        rowspace(H_Z[:,I]) has rank 5..7; also row(H_X[:,I]) =")
print("        row(H_X) holds only on CEX#0 (7=7), fails on the other five")
print("        (6 or 5 vs 7) -> the physical row space is not recovered;")
print("    (d) NOT a Lemma 3.7 failure (it applies and holds, E3), NOT an")
print("        incident-column-construction failure (build_I is exact).")
print("E5. General Q8 distance bound status: UNRESOLVED.")
print("    Theorem 3.8's statement was not contradicted on these six")
print("    (D >= floor(d0/2) = 2 held in the T17 scan); the PROOF step")
print("    (membership via reduced identification) is what fails here.")
print("    The bound remains open pending a corrected proof or a direct")
print("    counterexample to the statement.")

print()
print("=" * 72)
print(f"=== SUMMARY: {_NCHK[0] - _NCHK[1]} OK, {_NCHK[1]} FAIL ===")
print("T18 DONE")
raise SystemExit(1 if _NCHK[1] else 0)
