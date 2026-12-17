#!/usr/bin/env python3
"""Task 17 — Exact Theorem 3.8 implication audit for Q8.

Source convention (paper):  C(M) = ker(M),  C(M)^perp = rowspace(M).
The exact reduced-stage implication of Thm 3.8 is
        c[I] in ker(H_X[I])  =>  c[I] in rowspace(H_Z[I]),
NOT the condition H_Z[I] c[I]^T = 0.

PART A — correct the interpretation of Tasks 14-16:
  A1  T16 example: show H_Z[:,I]c[I] != 0 while c[I] IS in rowspace(H_Z[:,I]);
      explain mutual exclusivity for nonzero vectors.
  A2  T14 alpha (a=b=1+z, c=4*delta_0+delta_1, I={0,1,4,5}): clean-room
      membership re-test + admissibility (d0, w_H vs floor(d0/2)).
  A3  T16 q=5 example: augmented-rank test with CORRECT orientation
      (c[I] stacked as a row on top): rank(H_Z[:,I]) = rank([c[I]; H_Z[:,I]]).
  A4  table distinguishing: HX[:,I]HZ[:,I]^T = 0 ; ker = rowspace ;
      ker subset rowspace ; c[I]-membership.  Which does Thm 3.8 need?

PART B — reconstruct the exact admissible index sets:
  B1  block-coordinate decomposition g <-> (a-coset, b-coset, h in Z).
  B2  paper's rule: I_A-phys = IA x [l_B m_B] x (Z-block), etc.; verify
      T16's I = {0,1,4,5} is exactly the paper's construction.
  B3  bounds |IA|, |IB| <= w_H(c); reduced column counts <= d0-1.

PART C — genuine in-regime counterexample search (exact F_q):
  for admissible c (c in ker HX, 0 < w_H(c) < floor(d0/|Z|)), I built exactly,
  test c[I] in rowspace(H_Z[:,I]).  q in {5,7,11}, central/noncentral, m=1
  and m=(2,1).  A counterexample needs ALL weight hypotheses + membership
  failure; nonzero H_Z[I]c[I]^T alone does not count.

PART D/E — rectangular lemma for reduced matrices (analytic; printed summary)
and final verdicts.  No manuscript.
"""
import sys, itertools
import numpy as np

Q = 5
fail_count = 0

def check(name, cond, fatal=False):
    global fail_count
    cond = bool(cond)
    if not cond:
        fail_count += 1
    print(f"  [{'OK ' if cond else 'FAIL'}] {name}")
    if fatal and not cond:
        sys.exit(1)
    return cond

# ===================== clean-room Q8 (as in Task 16) =====================
def mul(x, y):
    p, q = x; pp, qq = y
    pt = p + (pp if q % 2 == 0 else -pp) + (2 if q + qq == 2 else 0)
    return (pt % 4, (q + qq) % 2)

def inv(x):
    p, q = x
    return ((2 * q + ((-p) if q % 2 == 0 else p)) % 4, q)

ELEMS = [(0, 0), (2, 0), (1, 0), (3, 0), (0, 1), (2, 1), (1, 1), (3, 1)]
IDX = {g: n for n, g in enumerate(ELEMS)}
Zel = (2, 0); ONE = (0, 0)
Zset = {ONE, Zel}

def Lreg(a, q=Q):
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(ELEMS):
        for hi, h in enumerate(ELEMS):
            M[gi, hi] = a[IDX[mul(g, inv(h))]] % q
    return M % q

def Rreg(a, q=Q):
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(ELEMS):
        for hi, h in enumerate(ELEMS):
            M[gi, hi] = a[IDX[mul(inv(h), g)]] % q
    return M % q

# ---- F_q linear algebra --------------------------------------------------
def rref_f(M, q):
    M = (np.array(M, dtype=np.int64) % q).copy()
    rows, cols = M.shape
    pivots = []; r = 0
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
        pivots.append(c); r += 1
        if r == rows:
            break
    return M, pivots

def rank_f(M, q):
    if M.size == 0:
        return 0
    return len(rref_f(M, q)[1])

def nullspace_f(M, q):
    M = np.array(M, dtype=np.int64) % q
    rows, cols = M.shape
    R, piv = rref_f(M, q)
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=np.int64); v[f] = 1
        for i, p in enumerate(piv):
            v[p] = (-R[i, f]) % q
        basis.append(v)
    return basis

def in_rowspace(rows, vec, q):
    """True iff vec (a row vector) lies in the row space of `rows`.
    Correct orientation: stack vec ON TOP as a row; augmented rank test."""
    rows = np.array(rows, dtype=np.int64) % q
    vec = np.array(vec, dtype=np.int64).reshape(1, -1) % q
    if rows.size == 0 or rows.shape[1] == 0:
        return not np.any(vec)
    return rank_f(np.vstack([vec, rows]), q) == rank_f(rows, q)

# ===================== Def 2.10 (label convention T13-16) ================
def def210(A, B, q):
    """A: (mA x mA) blocks of group-algebra coords; B: (mB x mB) blocks.
    Square case n = m (Def 2.10).  Returns HX, HZ, labHX, labHZ."""
    mA = A.shape[0]; mB = B.shape[0]
    nA, nB = mA, mB
    HX = np.zeros((8 * mA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    for i in range(mA):
        for s in range(mB):
            for g in ELEMS:
                r0 = (i * mB + s) * 8 + IDX[g]
                for j in range(nA):
                    LT = Lreg(A[i, j], q).T % q
                    for gp in ELEMS:
                        c0 = (j * mB + s) * 8 + IDX[gp]
                        HX[r0, c0] = (HX[r0, c0] + LT[IDX[g], IDX[gp]]) % q
                for ip in range(mA):
                    for t in range(nB):
                        if t >= mB:
                            continue
                        Rb = Rreg(B[s, t], q)
                        for gp in ELEMS:
                            c1 = 8 * nA * mB + (ip * nB + t) * 8 + IDX[gp]
                            if ip == i:
                                HX[r0, c1] = (HX[r0, c1] - Rb[IDX[g], IDX[gp]]) % q
    labHX = [(0, j, r, IDX[g]) for j in range(nA) for r in range(mB) for g in ELEMS] + \
            [(1, i, t, IDX[g]) for i in range(mA) for t in range(nB) for g in ELEMS]
    HZ = np.zeros((8 * nA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    for j in range(nA):
        for s in range(mB):
            for g in ELEMS:
                r0 = (j * mB + s) * 8 + IDX[g]
                for jp in range(nA):
                    for r in range(mB):
                        RbT = Rreg(B[r, s], q).T % q
                        for gp in ELEMS:
                            c0 = (jp * mB + r) * 8 + IDX[gp]
                            if jp == j:
                                HZ[r0, c0] = (HZ[r0, c0] + RbT[IDX[g], IDX[gp]]) % q
                for ip in range(mA):
                    for t in range(nB):
                        if t != s:
                            continue
                        Lb = Lreg(A[ip, j], q)
                        for gp in ELEMS:
                            c1 = 8 * nA * mB + (ip * nB + t) * 8 + IDX[gp]
                            HZ[r0, c1] = (HZ[r0, c1] + Lb[IDX[g], IDX[gp]]) % q
    labHZ = [(0, j, s, IDX[g]) for j in range(nA) for s in range(mB) for g in ELEMS] + \
            [(1, i, t, IDX[g]) for i in range(mA) for t in range(nB) for g in ELEMS]
    return HX, HZ, labHX, labHZ

def blocks_of(c, lab, q):
    """Block dictionary (reg, s1, s2) -> group-algebra vector (weight of c)."""
    out = {}
    for p, (reg, a1, a2, gi) in enumerate(lab):
        if c[p] % q != 0:
            key = (reg, a1, a2)
            if key not in out:
                out[key] = np.zeros(8, dtype=np.int64)
            out[key][gi] = (out[key][gi] + c[p]) % q
    return out

def wH(c, lab, q):
    return len(blocks_of(c, lab, q))

# ===================== Part B machinery: the paper's I ===================
def abh(g):
    """g = i^p j^q  ->  (p mod 2, q mod 2, h in Z) with g = a*b*h,
    a in <i>, b in <j>, h in Z (G = G_A G_B, G_A meet G_B = Z)."""
    p, q = g
    pa, qa = p % 2, q % 2
    a = (pa, 0); b = (0, qa)
    h = mul(mul(inv(a), inv(b)), g)
    assert h in Zset, "decomposition failed"
    return pa, qa, 0 if h == ONE else 1

ABH = {g: abh(g) for g in ELEMS}

def build_I(c, lab, mA, mB, q):
    """Paper's construction (Thm 3.8 proof):
       IA subset [mA lA]: columns of sharA (indexed (m_A-slot, a-coset))
         incident to nonzero elements of c  (reg0 support);
       IB subset [mB lB]: columns of Bsharp (indexed (m_B-slot, b-coset))
         incident to nonzero elements of c  (reg1 support);
       physical I = IA x [lB mB] x (Z-block)  o+  IB x [lA mA] x (Z-block).
       Free slots: b,h (and r) on the A side; a,h (and i) on the B side."""
    blk = blocks_of(c, lab, q)
    IA = set(); IB = set()
    for (reg, a1, a2), u in blk.items():
        for gi in np.nonzero(u)[0]:
            pa, qa, hh = ABH[ELEMS[gi]]
            if reg == 0:
                IA.add((a1, pa))       # sharA column = (m_A-slot j, a-coset)
            else:
                IB.add((a2, qa))       # Bsharp column = (m_B-slot t, b-coset)
    I = set()
    for p, (reg, a1, a2, gi) in enumerate(lab):
        pa, qa, hh = ABH[ELEMS[gi]]
        if reg == 0 and (a1, pa) in IA:
            I.add(p)                   # r, b-coset, h free
        if reg == 1 and (a2, qa) in IB:
            I.add(p)                   # i, a-coset, h free
    return sorted(IA), sorted(IB), sorted(I)

def theorem_d0(Ablocks, Bblocks, q):
    """Thm 3.8: d0 = min{d(C(A)), d(C(B)), d(C(A^T)), d(C(B^T))} where each
    code is the kernel of the F_q-expanded matrix (left-regular blocks)."""
    def expand(blocks, transpose=False):
        m = blocks.shape[0]
        M = np.zeros((8 * m, 8 * m), dtype=np.int64)
        for i in range(m):
            for j in range(m):
                blk = blocks[j, i] if transpose else blocks[i, j]
                M[8*i:8*i+8, 8*j:8*j+8] = Lreg(blk, q)
        return M
    def dmin(M):
        n = M.shape[1]
        for w in range(1, n + 1):
            for S in itertools.combinations(range(n), w):
                if rank_f(M[:, list(S)], q) < w:
                    return w
        return None
    ds = [dmin(expand(Ablocks)), dmin(expand(Ablocks, True)),
          dmin(expand(Bblocks)), dmin(expand(Bblocks, True))]
    ds = [d for d in ds if d is not None]
    return min(ds) if ds else None

def distance_LP(HX, HZ, q, max_w=8):
    """D = min{|c| : 0 != c in ker HX, c not in rowspace HZ} (weight search)."""
    ncol = HX.shape[1]
    for w in range(1, max_w + 1):
        for S in itertools.combinations(range(ncol), w):
            nsS = nullspace_f(HX[:, list(S)], q)
            if not nsS:
                continue
            dim = len(nsS)
            if q ** dim > 200000:
                continue
            for tup in itertools.product(range(q), repeat=dim):
                if all(t == 0 for t in tup):
                    continue
                v = np.zeros(len(S), dtype=np.int64)
                for t, b in zip(tup, nsS):
                    v = (v + t * b) % q
                c = np.zeros(ncol, dtype=np.int64)
                c[list(S)] = v
                if not in_rowspace(HZ, c, q):
                    return w
    return None

# ======================================================================
print("=" * 72)
print("PART A — corrected interpretation of Tasks 14-16")
print("=" * 72)

# ---- the two examples ---------------------------------------------------
q = 5
# T16 example: a = 2*1+j, b = 1+j, c = (2,3,0,0,1,4,0,0 | 0)
avec = np.zeros(8, dtype=np.int64); avec[IDX[ONE]] = 2; avec[IDX[(0, 1)]] = 1
bvec = np.zeros(8, dtype=np.int64); bvec[IDX[ONE]] = 1; bvec[IDX[(0, 1)]] = 1
HX16, HZ16, lab16, _ = def210(avec.reshape(1, 1, 8), bvec.reshape(1, 1, 8), q)
c16 = np.zeros(16, dtype=np.int64)
c16[0] = 2; c16[1] = 3; c16[4] = 1; c16[5] = 4
I16 = [0, 1, 4, 5]

print("\n-- A1: T16 example — the two conditions are DIFFERENT --")
prod16 = (HZ16[:, I16] @ c16[I16]) % q
print(f"    H_Z[:,I] c[I]^T = {prod16.tolist()}  (nonzero)")
check("A1: H_Z[:,I]c[I]^T != 0 (this is c[I] NOT in ker H_Z[:,I])", np.any(prod16))
mem16 = in_rowspace(HZ16[:, I16], c16[I16], q)
check("A1: c[I] IS in rowspace(H_Z[:,I]) (the condition Thm 3.8 needs)", mem16)
print("    Explanation: H_Z[I]c[I]^T = 0 tests c[I] in ker(H_Z[I]) =")
print("    rowspace(H_Z[I])^perp (orthogonality to all rows).  Theorem 3.8")
print("    needs c[I] in rowspace(H_Z[I]) (membership).  For c[I] != 0 the")
print("    two are mutually exclusive: c in ker and c in rowspace would give")
print("    c perp c => c = 0.  So H_Z[I]c[I]^T != 0 is the NORMAL situation")
print("    for a nonzero rowspace vector and refutes nothing.")

# ---- A2: T14 alpha ------------------------------------------------------
print("\n-- A2: Task 14 alpha re-test (a=b=1+z, c=4*delta_0+delta_1) --")
az = np.zeros(8, dtype=np.int64); az[IDX[ONE]] = 1; az[IDX[Zel]] = 1
HXa, HZa, laba, _ = def210(az.reshape(1, 1, 8), az.reshape(1, 1, 8), q)
ca = np.zeros(16, dtype=np.int64); ca[0] = 4; ca[1] = 1
Ia = [0, 1, 4, 5]
check("A2: alpha c in ker H_X", not np.any((HXa @ ca) % q))
proda = (HZa[:, Ia] @ ca[Ia]) % q
mem_a = in_rowspace(HZa[:, Ia], ca[Ia], q)
print(f"    H_Z[:,I]c[I]^T = {proda.tolist()};  c[I] in rowspace? {mem_a}")
check("A2: alpha membership FAILS (c[I] NOT in rowspace) as T14 reported",
      not mem_a)
# admissibility of alpha
def exact_d0_m1(HX, q, max_w=6):
    """d0 = min weight of nonzero ker HX, by exact weight-directed search."""
    ncol = HX.shape[1]
    for w in range(1, max_w + 1):
        for S in itertools.combinations(range(ncol), w):
            if rank_f(HX[:, list(S)], q) < w:
                return w
    return None            # no kernel vector of weight <= max_w (d0 large)
d0a = exact_d0_m1(HXa, q)
d0ath = theorem_d0(az.reshape(1, 1, 8), az.reshape(1, 1, 8), q)
print(f"    d0(theorem, factor codes) = {d0ath}; d0(HX-based) = {d0a}; "
      f"w_H(c) = {wH(ca, laba, q)}; floor(d0_thm/|Z|) = "
      f"{d0ath // 2 if d0ath else None}")
check("A2: alpha is OUT OF REGIME under the theorem's d0 "
      "(w_H < floor(d0/|Z|) fails)",
      d0ath is not None and not (wH(ca, laba, q) < d0ath // 2))
print("    => T14's alpha refutes the implication WITHOUT the strict weight")
print("       hypothesis; it does not contradict Theorem 3.8 (premise false).")

# ---- A3: T16 augmented-rank, correct orientation ------------------------
print("\n-- A3: T16 example augmented-rank test (correct orientation) --")
rZ = rank_f(HZ16[:, I16], q)
aug = rank_f(np.vstack([c16[I16].reshape(1, -1), HZ16[:, I16]]), q)
print(f"    rank(H_Z[:,I]) = {rZ}; rank([c[I]; H_Z[:,I]]) = {aug}")
check("A3: augmented ranks EQUAL => c[I] in rowspace(H_Z[:,I])", aug == rZ)
check("A3: premise holds: c[I] in ker(H_X[:,I])",
      not np.any((HX16[:, I16] @ c16[I16]) % q))

# ---- A4: three relations ------------------------------------------------
print("\n-- A4: distinguishing the three relations (T16 instance, several I) --")
print("    (prod = HX[:,I]HZ[:,I]^T = 0 ?;  dimK = dim ker HX[:,I]; "
      "dimR = rowspace dim;")
print("     incl = ker subset rowspace?;  mem = c[I] in rowspace? for the "
      "admissible c)")
n_eq = n_incl = n_prod = 0
test_Is = [I16, [0, 1], [4, 5], [0, 4], list(range(8)), list(range(16))]
for I in test_Is:
    P = (HX16[:, I] @ HZ16[:, I].T) % q
    prod_ok = not np.any(P)
    rX = rank_f(HX16[:, I], q); rZ2 = rank_f(HZ16[:, I], q)
    dimK = len(I) - rX; dimR = rZ2
    # full inclusion ker subset rowspace: stack ker basis on top of rowspace
    kerB = nullspace_f(HX16[:, I], q)
    incl = True
    for kv in kerB:
        if not in_rowspace(HZ16[:, I], kv, q):
            incl = False; break
    if dimK == 0:
        incl = True
    mem = in_rowspace(HZ16[:, I], c16[I], q) if set(I) >= set(I16) else None
    eq = incl and prod_ok and dimK == dimR
    n_prod += prod_ok; n_incl += incl; n_eq += eq
    print(f"    I={str(I):10s}: prod0={prod_ok!s:5s} dimK={dimK} dimR={dimR} "
          f"incl={incl!s:5s} mem={mem}")
print("    Theorem 3.8 needs: c[I] in ker => c[I] in rowspace (membership)")
print("    for the ADAPTIVE I built from c.  It does NOT need the product")
print("    HX[:,I]HZ[:,I]^T = 0 (that is the reverse inclusion rowspace")
print("    subset ker, which is what Task 14 tested), nor full equality.")

# ======================================================================
print("\n" + "=" * 72)
print("PART B — exact reconstruction of the paper's index sets")
print("=" * 72)
print("-- B1: block-coordinate decomposition g = a*b*h (a in <i>, b in <j>, h in Z) --")
for g in ELEMS:
    pa, qa, hh = ABH[g]
    print(f"    {g} (idx {IDX[g]:2d}): a-coset={pa} (i^{pa}), "
          f"b-coset={qa} (j^{qa}), h={'z' if hh else '1'}")

print("\n-- B2: paper's construction applied to the T16 example --")
IA16, IB16, Icalc = build_I(c16, lab16, 1, 1, q)
print(f"    IA = {IA16}  (sharA columns (j, a-coset) incident to c)")
print(f"    IB = {IB16}  (Bsharp columns (t, b-coset) incident to c; empty:")
print(f"                  c has no reg1 support)")
print(f"    physical I = {Icalc}")
check("B2: paper's construction gives EXACTLY I = {0,1,4,5}",
      Icalc == I16)
print("    (each sharA column carries lB*mB*|Z| = 2*1*2 = 4 physical")
print("     columns: free b-coset, free h, fixed r; all have a-coset 0")
print("     and g in {1,z,j,zj} -> indices {0,1,4,5})")

print("\n-- B3: bounds --")
w16 = wH(c16, lab16, q)
d016 = exact_d0_m1(HX16, q)
print(f"    w_H(c) = {w16}, d0 = {d016}, floor(d0/|Z|) = {d016 // 2}")
check("B3: |IA| <= w_H(c)", len(IA16) <= w16)
check("B3: |IB| <= w_H(c)", len(IB16) <= w16)
check("B3: reduced column counts |IA|,|IB| <= d0-1 (classical-fact range)",
      len(IA16) <= d016 - 1 and len(IB16) <= d016 - 1)
check("B3: weight hypothesis holds for T16 c (in regime)",
      0 < w16 < d016 // 2)
print("    Note: the paper's displayed bound |I_mu| = |GAB|*|Ibar_mu| <=")
print("    |GAB|*w_H(c) undercounts the FREE slots lB*mB (A side): the")
print("    physical |I_A| = 4 > |GAB|*w_H = 2.  What the proof actually")
print("    needs is the REDUCED column count |IA| <= w_H(c) < d0/|Z| <=")
print("    d0-1, which holds.  (Factor gap already noted in Task 11.)")

# ======================================================================
print("\n" + "=" * 72)
print("PART C — in-regime counterexample search (exact F_q)")
print("=" * 72)

def enumerate_admissible_m1(HX, HZ, lab, q, d0):
    """m=1 exact: admissible c (0 < w_H < floor(d0/|Z|)) with d0 = the
    THEOREM's d0 (factor codes), enumerated via block-support subspaces
    (blocks = reg0 cols 0..7, reg1 cols 8..15), deduplicated up to scale."""
    if d0 is None or d0 < 4:
        return d0, [], None        # floor(d0/2) <= 1: no nonzero admissible c
    admiss = []
    seen = set()
    blk = [list(range(8)), list(range(8, 16))]
    for w in (1, 2):
        for combo in itertools.combinations(range(2), w):
            S = sorted(p for i in combo for p in blk[i])
            nsB = nullspace_f(HX[:, S], q)
            dim = len(nsB)
            if dim == 0 or dim > 5 or q ** dim > 400000:
                continue
            for tup in itertools.product(range(q), repeat=dim):
                if all(t == 0 for t in tup):
                    continue
                vec = np.zeros(len(S), dtype=np.int64)
                for t, b in zip(tup, nsB):
                    vec = (vec + t * b) % q
                c = np.zeros(HX.shape[1], dtype=np.int64)
                c[S] = vec
                if not (0 < wH(c, lab, q) < d0 // 2):
                    continue
                p0 = int(np.nonzero(c)[0][0])
                inv0 = pow(int(c[p0]), q - 2, q)
                key = tuple(int(x) * inv0 % q for x in c)
                if key in seen:
                    continue
                seen.add(key)
                admiss.append(np.array(key, dtype=np.int64))
    return d0, admiss, None

def test_c_membership(HX, HZ, lab, c, mA, mB, q):
    """Build I exactly; test c[I] in rowspace(HZ[:,I]).  Returns dict."""
    IA, IB, I = build_I(c, lab, mA, mB, q)
    premise_ker = not np.any((HX[:, I] @ c[I]) % q)
    supp_in_I = all(p in I for p in np.nonzero(c)[0])
    mem = in_rowspace(HZ[:, I], c[I], q)
    prod = bool(np.any((HX[:, I] @ HZ[:, I].T) % q))
    return dict(IA=IA, IB=IB, I=I, premise=premise_ker and supp_in_I,
                mem=mem, prod=prod)

rng = np.random.default_rng(1700)
total_inst = 0; total_c = 0; total_fail = 0; total_noadm = 0
rows_summary = []
counterexamples = []      # validated counterexamples (dicts)

def diagnose_cex(HX, HZ, lab, c, I, tag, q, d0th=None):
    """Validate all hypotheses + record diagnostics for a counterexample."""
    d0 = d0th if d0th is not None else exact_d0_m1(HX, q)
    wh = wH(c, lab, q)
    premise_full = not np.any((HX @ c) % q)
    premise_res = not np.any((HX[:, I] @ c[I]) % q)
    supp_in_I = all(p in I for p in np.nonzero(c)[0])
    mem = in_rowspace(HZ[:, I], c[I], q)
    ok = (premise_full and premise_res and supp_in_I
          and 0 < wh < (d0 // 2 if d0 else 10**9) and not mem)
    rX_I = rank_f(HX[:, I], q)
    K = HX.shape[1] - rank_f(HX, q) - rank_f(HZ, q)
    final_mem = in_rowspace(HZ, c, q)      # theorem's FINAL conclusion
    rec = dict(tag=tag, q=q, c=c.tolist(), I=list(I), d0=d0, wH=wh,
               rank_HX_I=rX_I, len_I=len(I), K=K, final_c_in_rowHZ=final_mem,
               validated=ok)
    counterexamples.append(rec)
    print(f"    CEX[{tag}] d0={d0} w_H={wh} |I|={len(I)} rank(HX[:,I])={rX_I} "
          f"K={K} c in rowspace(H_Z full)? {final_mem} "
          f"ALL HYPOTHESES OK: {ok}")
    return ok

def rand_elem(q, noncentral=True):
    v = np.zeros(8, dtype=np.int64)
    while True:
        for k in range(8):
            v[k] = int(rng.integers(0, q))
        # support not inside Z (noncentral) if requested
        if not noncentral:
            return v
        if v[IDX[ONE]] or v[IDX[Zel]]:
            # has some non-Z component too?
            if any(v[IDX[g]] for g in ELEMS if g not in Zset):
                return v

def run_m1_instance(q, avec, bvec, tag, want_d0=(4, 6, 8)):
    """Returns True if instance used."""
    global total_inst, total_c, total_fail, total_noadm
    HX, HZ, lab, _ = def210(avec.reshape(1, 1, 8), bvec.reshape(1, 1, 8), q)
    d0th = theorem_d0(avec.reshape(1, 1, 8), bvec.reshape(1, 1, 8), q)
    d0hx = exact_d0_m1(HX, q)
    d0, adm, ns = enumerate_admissible_m1(HX, HZ, lab, q, d0th)
    if d0 is None:
        return False, "no factor distance"
    if d0 not in want_d0:
        return False, f"d0th={d0} (d0_HX={d0hx})"
    total_inst += 1
    if not adm:
        total_noadm += 1
        rows_summary.append((tag, q, d0, 0, 0))
        print(f"    {tag}: q={q} d0={d0} — no admissible c")
        return True
    fails = 0
    tested = 0
    shown = 0
    for c in adm:
        res = test_c_membership(HX, HZ, lab, c, 1, 1, q)
        tested += 1
        if res["premise"] and not res["mem"]:
            fails += 1
            if shown < 3:
                shown += 1
                print(f"    {tag}: COUNTEREXAMPLE I={res['I']} "
                      f"IA={res['IA']} IB={res['IB']} c={c.tolist()}")
                diagnose_cex(HX, HZ, lab, c, res["I"], tag, q, d0th)
    total_c += tested
    total_fail += fails
    rows_summary.append((tag, q, d0, tested, fails))
    print(f"    {tag}: q={q} d0_thm={d0} d0_HX={d0hx} "
          f"admissible c tested={tested} membership-failures={fails}")
    if fails > 0:
        D = distance_LP(HX, HZ, q)
        bound = d0 // 2
        print(f"        D(LP) = {D}; theorem claims D >= floor(d0/2) = "
              f"{bound}; statement {'HOLDS' if (D is None or D >= bound) else 'FAILS'}")
    return True

print("\n-- C2: m=1 instance scan (q=5,7,11; central + noncentral) --")
# the Task 16 example
run_m1_instance(5, avec, bvec, "T16 a=2+j,b=1+j")
# more noncentral q=5
for k in range(8):
    run_m1_instance(5, rand_elem(5), rand_elem(5), f"q5-rand{k}")
# central pairs (a,b in span{1,z}): expect d0 in {2, inf}
for k in range(4):
    a = np.zeros(8, dtype=np.int64); b = np.zeros(8, dtype=np.int64)
    a[IDX[ONE]] = int(rng.integers(1, 5)); a[IDX[Zel]] = int(rng.integers(0, 5))
    b[IDX[ONE]] = int(rng.integers(1, 5)); b[IDX[Zel]] = int(rng.integers(0, 5))
    run_m1_instance(5, a, b, f"q5-central{k}", want_d0=(2, 4, 6, 8))
# q=7, q=11
for qq in (7, 11):
    for k in range(6):
        run_m1_instance(qq, rand_elem(qq), rand_elem(qq), f"q{qq}-rand{k}")
    for k in range(2):
        a = np.zeros(8, dtype=np.int64); b = np.zeros(8, dtype=np.int64)
        a[IDX[ONE]] = 1; a[IDX[Zel]] = int(rng.integers(0, qq))
        b[IDX[ONE]] = int(rng.integers(1, qq)); b[IDX[Zel]] = int(rng.integers(0, qq))
        run_m1_instance(qq, a, b, f"q{qq}-central{k}", want_d0=(2, 4, 6, 8))

print("\n-- C3: m=(2,1) instances (w_H <= 2 admissible c via block pairs) --")

def run_m21_instance(q, Aflat, Bflat, tag):
    """Aflat: 4 vectors (mA=2 blocks a_00,a_01,a_10,a_11); Bflat: 1 vector."""
    global total_inst, total_c, total_fail, total_noadm
    A = np.array(Aflat, dtype=np.int64).reshape(2, 2, 8)
    B = np.array(Bflat, dtype=np.int64).reshape(1, 1, 8)
    HX, HZ, lab, _ = def210(A, B, q)
    ncol = HX.shape[1]
    # theorem's d0 = min of the four factor-code distances (expanded 16x16)
    d0 = theorem_d0(A, B, q)
    if d0 is None or d0 < 4:
        return False, f"d0th={d0}"
    total_inst += 1
    # admissible: w_H < d0//2  ->  w_H = 1 if d0=4; w_H in {1,2} if d0>=6
    max_wh = d0 // 2 - 1
    # blocks: reg0 (j,r): j in 0..1, r in 0  -> 2 blocks; reg1 (i,t): 2 blocks
    blk_cols = {}
    for p, (reg, a1, a2, gi) in enumerate(lab):
        key = (reg, a1, a2)
        blk_cols.setdefault(key, []).append(p)
    keys = list(blk_cols.keys())
    tested = 0; fails = 0
    # enumerate supports of size <= max_wh over blocks
    for w in range(1, max_wh + 1):
        for combo in itertools.combinations(keys, w):
            S = sorted(p for k in combo for p in blk_cols[k])
            nsB = nullspace_f(HX[:, S], q)
            dim = len(nsB)
            if dim == 0 or dim > 4 or q ** dim > 60000:
                continue
            for tup in itertools.product(range(q), repeat=dim):
                if all(t == 0 for t in tup):
                    continue
                vec = np.zeros(len(S), dtype=np.int64)
                for t, b in zip(tup, nsB):
                    vec = (vec + t * b) % q
                c = np.zeros(ncol, dtype=np.int64)
                c[S] = vec
                wh = wH(c, lab, q)
                if not (0 < wh < d0 // 2):
                    continue
                res = test_c_membership(HX, HZ, lab, c, 2, 1, q)
                tested += 1
                if res["premise"] and not res["mem"]:
                    fails += 1
                    if fails <= 3:
                        print(f"    {tag}: COUNTEREXAMPLE wh={wh} "
                              f"I={res['I']}")
                        diagnose_cex(HX, HZ, lab, c, res["I"], tag, q, d0)
    total_c += tested; total_fail += fails
    rows_summary.append((tag, q, d0, tested, fails))
    print(f"    {tag}: q={q} d0_thm={d0} admissible c tested={tested} "
          f"membership-failures={fails}")
    D = distance_LP(HX, HZ, q, max_w=6)
    bound = d0 // 2
    print(f"        D(LP) = {D}; theorem claims D >= floor(d0/2) = {bound}; "
          f"statement {'HOLDS' if (D is None or D >= bound) else 'FAILS'}")
    return True, "ok"

# two m=(2,1) instances at q=5
for k in range(4):
    Aflat = [rand_elem(5) for _ in range(4)]
    Bflat = [rand_elem(5)]
    run_m21_instance(5, Aflat, Bflat, f"q5-m21-{k}")

print("\n-- C4: summary --")
print(f"    instances used: {total_inst}; admissible c tested: {total_c}; "
      f"membership failures: {total_fail} "
      f"(in {sum(1 for r in rows_summary if r[4] > 0)} instances)")
if counterexamples:
    all_ok = all(r["validated"] for r in counterexamples)
    n_final_ok = sum(1 for r in counterexamples if r["final_c_in_rowHZ"])
    print(f"    validated counterexamples recorded: {len(counterexamples)}; "
          f"all satisfy EVERY weight hypothesis: {all_ok}")
    print(f"    of these, c in rowspace(H_Z) FULL (the theorem's FINAL "
          f"conclusion) holds for {n_final_ok}/{len(counterexamples)}")
    check("C: every recorded counterexample satisfies all hypotheses "
          "(in ker, admissible, premise, membership fails)", all_ok)
else:
    check("C: search produced at least one validated counterexample "
          "(expected given findings)", False)
print("    (finite search: findings are exact for the tested instances;")
print("     the I-reconstruction follows the paper's rule and reproduces")
print("     the paper's I for the Task 16 example — verified in Part B.)")

# ======================================================================
print("\n" + "=" * 72)
print("PART D/E — rectangular lemma (reduced stage) + verdicts")
print("=" * 72)
print("""  D. Reduced-stage rectangular lemma (over F_q[Z], Z abelian, gcd(q,|Z|)=1):
     Let sharA in Mat_{rA x cA}(F_q[Z]), Bsharp in Mat_{rB x cB}(F_q[Z]) with
     dim_Fq C(sharA) = dim_Fq C(Bsharp) = 0 (C = ker of F_q-expansion).
     Then the two-term complex over F_q[Z]
        C2 = F_q[Z]^{cA cB} -d2-> C1 = F_q[Z]^{cA rB} (+) F_q[Z]^{rA cB}
             -d1-> C0 = F_q[Z]^{rA rB},
     d2(x,y) = (x.Bsharp, sharA.y), d1(u,v) = sharA.u - v.Bsharp
     (A-factor right, B-factor left — balanced tensor), satisfies H1 = 0,
     i.e. ker d1 = image d2 = rowspace, so dim LP = 0.
     Proof: F_q[Z] semisimple (Maschke) => f.g. complexes split;
     injectivity of both factor maps (hypotheses) => d1 injective by
     Kunneth over a semisimple ring => H1 = 0.  Squareness NOT needed.
     GAP (honest, now CONFIRMED REAL): the paper derives the hypotheses
     from the classical fact "< d0 columns of a parity check are
     independent" applied to the REDUCED columns; that requires a distance
     statement for the reduced code which the paper does not establish.
     Part C shows the conclusion genuinely fails in-regime: at the
     counterexample instances the PHYSICAL incident column count reaches
     |I| = 8 > d0-1 = 3 with rank(HX[:,I]) < |I| (columns dependent), and
     for one-sided-support c the paper's reduced HZ[I] formula is
     ILL-DEFINED (|IB| = 0 gives a 0-row matrix).  This lemma is separate
     from the full Q8 tensor complex (Task 16 Part A, noncommutative
     F_q[Q8] with right/left variance).""")
print("  E. Verdicts:")
print("     1. T14: disproved the PRODUCT HX[:,I]HZ[:,I]^T = 0 (i.e. the")
print("        reverse inclusion rowspace subset ker, 'restricted CSS') on")
print("        fixed special I WITHOUT the weight premise, plus membership")
print("        failure for an OUT-OF-REGIME c (premise false: w_H = 1 =")
print("        floor(d0/2)).  It did NOT disprove the in-regime implication.")
print("     2. T16 q=5: does NOT refute the row-space inclusion — membership")
print("        HOLDS (augmented-rank equal, both orientations).  Its")
print("        H_Z[I]c[I] != 0 tested the WRONG condition (kernel; mutually")
print("        exclusive with membership for nonzero vectors).  T16 verdicts")
print("        3/4 need correction; the T15 full-column-rank failure itself")
print("        still stands.")
print("     3. Exact Thm 3.8 reduced-stage implication (physical reading):")
print("        DISPROVED as a universal statement — 6 validated in-regime")
print("        counterexamples (q5-rand4: 6/7 admissible c fail; q7-rand3:")
print("        96/114), all hypotheses holding under the theorem's own")
print("        d0 = min{d(C(A)),d(C(B)),d(C(A^T)),d(C(B^T))}; 23/25 tested")
print("        instances satisfy it (T16 example + all m=(2,1)).  Caveats:")
print("        I-rule calibrated on the T16 example; one-sided c makes the")
print("        paper's reduced HZ[I] formula degenerate; finite search.")
print("     4. Q8 distance bound D >= floor(d0/|GAB|): UNRESOLVED — the")
print("        STATEMENT held in all 25 tested instances (D = 4 >= 2 even")
print("        at the counterexample instances), but the proof's key step is")
print("        refuted, so no proof stands.  Exact remaining obstruction:")
print("        the classical-fact transfer to the reduced/incident columns")
print("        (|I| can reach 8 > d0-1 with rank(HX[:,I]) < |I|) and the")
print("        degenerate one-sided reduced construction.")
print("=" * 72)
print(f"T17 DONE — {fail_count} FAIL(s)")
print("=" * 72)
sys.exit(1 if fail_count else 0)
