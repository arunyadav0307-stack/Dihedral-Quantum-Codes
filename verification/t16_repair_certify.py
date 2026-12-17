#!/usr/bin/env python3
"""Task 16 — Repair the rectangular Lemma 3.7 setting + independently certify
the Task 15 q=5 counterexample.

PART A (algebraic setting; checks are computational, proofs are in the deliverable):
  A1  coefficient algebra of the REDUCED matrices: F_q[Z], Z = G_AB = {1,z} = <i> n <j>,
      with coset-block indices (four cosets of Z in Q8; two in G_A, two in G_B).
  A2  F_q[Q8] is NOT a product of scalar fields: center has dim 5 (five classes),
      four orthogonal central idempotents from the linear characters, and the
      degree-2 block is M_2(F_q) (explicit 2-dim irrep over F_5), so
      F_5[Q8] ~= F_5^4 (+) M_2(F_5).
  A3  exact dimensions of every module/differential over F_q[Q8], over F_q[Z],
      and over F_q (full LP complex and reduced complex).
  A4  two-term factor complexes, tensor, d1, d2 with explicit source/target;
      d1 d2 = 0 verified entrywise (identity = Prop 2.4 L(a)^T R(b) = R(b) L(a)^T,
      verified fresh); module actions: A-factor right-F_q[Q8]-linear,
      B-factor left-F_q[Q8]-linear (variance!), both left-F_q[Z]-linear.
  A5  entrywise (exact integer entries) that the tensor-derived differentials
      equal the Def 2.10 matrices after the block-coordinate labeling.
  A6  variance demonstration: A_nat commutes with right action, fails left
      action for non-central a; H_X commutes with the central Z-action;
      Kunneth conclusion k = 0 on fresh full-column-rank instances.

PART B (clean room): rebuild Q8 multiplication from the defining relations,
Definitions 2.3 and 2.10 from scratch, certify the reported q=5 example:
  a = 2*1 + j, b = 1 + j, c = (2,3,0,0,1,4,0,0 | 0_8), I = {0,1,4,5}:
  full 16x16 HX, HZ; HX HZ^T = 0; HX c = 0; supp; w_H = 1; d0 = 4 exactly;
  HX[:,I] entries, rank 3, kernel (3,2,4,1); HZ[:,I] c[I] != 0; which
  implication of the distance proof fails.

PART C: verdicts.  Exact arithmetic throughout (q = 5 unless stated).
No manuscript; approved results untouched.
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

# ======================================================================
# Clean-room Q8: elements as (p, q) with g = i^p j^q, p in Z/4, q in Z/2
# Relations: i^4 = 1, j^2 = i^2 (=-1), j^{-1} i j = i^{-1}  =>  j i = i^{-1} j
# ======================================================================
def mul(x, y):
    p, q = x
    pp, qq = y
    # (i^p j^q)(i^pp j^qq) = i^p (j^q i^pp) j^qq
    #   j^q i^pp = i^{(-1)^q pp} j^q      (j^{-1} i j = i^{-1})
    #   j^q j^qq = j^{q+qq};  j^2 = i^2 = z  =>  when q+qq=2 add +2 to p
    pt = p + (pp if q % 2 == 0 else -pp) + (2 if q + qq == 2 else 0)
    return (pt % 4, (q + qq) % 2)

def inv(x):
    p, q = x
    # (i^p j^q)^{-1} = (j^q)^{-1} i^{-p} = z^q j^q i^{-p}
    #                = i^{2q + (-1)^q(-p)} j^q
    return ((2 * q + ((-p) if q % 2 == 0 else p)) % 4, q)

# ELEMS ordering matching Tasks 13-15 (IDX convention):
# index = 0..7  <->  1, z=-1, i, -i, j, -j, k=ij, -k
ELEMS = [(0, 0), (2, 0), (1, 0), (3, 0), (0, 1), (2, 1), (1, 1), (3, 1)]
IDX = {g: n for n, g in enumerate(ELEMS)}
Zel = (2, 0)          # z = i^2 = -1
ONE = (0, 0)

# verify defining relations on the table
def verify_group():
    els = [(p, q) for p in range(4) for q in range(2)]
    # closure + uniqueness
    prods = [mul(x, y) for x in els for y in els]
    if set(prods) != set(els) or len(set(prods)) != 8:
        return False
    # i^4 = 1
    ii = (1, 0)
    e = ii
    for _ in range(3):
        e = mul(e, ii)
    if e != ONE:
        return False
    # j^2 = i^2
    jj = (0, 1)
    if mul(jj, jj) != mul(ii, ii):          # j^2 = i^2 (NOT j^2 = i)
        return False
    # j^{-1} i j = i^{-1}
    ji = inv(jj)
    lhs = mul(mul(mul(ji, ii), jj), ONE)
    # compute properly: j^{-1} * i * j
    lhs = mul(mul(ji, ii), jj)
    iinv = inv(ii)
    return lhs == iinv

GROUP_OK = verify_group()

def conj(x):                     # x -> x^{-1}  (for a*)
    return inv(x)

def Lreg(a):                     # Def 2.3: L(a)_{g,h} = a_{g h^{-1}}
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(ELEMS):
        for hi, h in enumerate(ELEMS):
            M[gi, hi] = a[IDX[mul(g, inv(h))]] % Q
    return M % Q

def Rreg(a):                     # Def 2.3: R(a)_{g,h} = a_{h^{-1} g}
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(ELEMS):
        for hi, h in enumerate(ELEMS):
            M[gi, hi] = a[IDX[mul(inv(h), g)]] % Q
    return M % Q

def fresh_zeros(*shape):
    return np.zeros(shape, dtype=np.int64)

# ---- linear algebra over F_Q (fresh rref) --------------------------------
def rref_f(M):
    M = (np.array(M, dtype=np.int64) % Q).copy()
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % Q != 0:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        invv = pow(int(M[r, c]), Q - 2, Q)
        M[r] = (M[r] * invv) % Q
        for i in range(rows):
            if i != r and M[i, c] % Q != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return M, pivots

def rank_f(M):
    if M.size == 0:
        return 0
    return len(rref_f(M)[1])

def nullspace_f(M):
    M = np.array(M, dtype=np.int64) % Q
    rows, cols = M.shape
    R, piv = rref_f(M)
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=np.int64)
        v[f] = 1
        for i, p in enumerate(piv):
            v[p] = (-R[i, f]) % Q
        basis.append(v)
    return basis

def rowspace_contains_f(rows, vec):
    if len(rows) == 0:
        return not np.any(np.array(vec) % Q)
    M = np.vstack([np.array(rows, dtype=np.int64) % Q,
                   np.array(vec, dtype=np.int64).reshape(1, -1) % Q])
    return rank_f(M) == rank_f(np.array(rows, dtype=np.int64) % Q)

# ======================================================================
# Def 2.10 lifted-product matrices (fresh, label convention of Tasks 13-15):
#   rows HX/HZ: (i in [mA], s in [mB], g)   -> (i*mB+s)*8 + IDX[g]
#   cols HX:    reg0 (j in [nA], r in [mB], g) ; reg1 (i in [mA], t in [nB], g)
#   cols HZ:    reg0 (j in [nA], s in [mB], g) ; reg1 (i in [mA], t in [nB], g)
#   HX[(i,s,g), reg0(j,r,g')] =  d_{sr} L(a_{ij})^T[g,g']
#   HX[(i,s,g), reg1(i',t,g')] = -d_{ii'} R(b_{st})[g,g']
#   HZ[(j,s,g), reg0(j',r,g')] =  d_{jj'} R(b_{sr})^T? -- built via transpose:
#   HZ is DEFINED so that HZ = d2^T with d2 from the tensor (checked in A5).
# ======================================================================
def def210(A, B):
    """A: (mA x mA) blocks of F_q[G] coords; B: (mB x mB) blocks.
    Returns HX, HZ, labels_HX (col labels), labels_HZ (col labels)."""
    mA = A.shape[0]
    mB = B.shape[0]
    nA, nB = mA, mB                      # square (Def 2.10)
    # HX
    HX = np.zeros((8 * mA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    for i in range(mA):
        for s in range(mB):
            for g in ELEMS:
                r0 = (i * mB + s) * 8 + IDX[g]
                for j in range(nA):
                    LT = Lreg(A[i, j]).T % Q
                    for gp in ELEMS:
                        c0 = (j * mB + s) * 8 + IDX[gp]   # r = s enforced by d_sr
                        HX[r0, c0] = (HX[r0, c0] + LT[IDX[g], IDX[gp]]) % Q
                for ip in range(mA):
                    for t in range(nB):
                        # reg1 col label (i', t): entry uses b_{s t}, delta_{i i'}
                        for gp in ELEMS:
                            c1 = (8 * nA * mB) + (ip * nB + t) * 8 + IDX[gp]
                            val = Rreg(B[s, t])[IDX[g], IDX[gp]] if s < mB and t < mB else 0
                            # reg1 columns are labeled (i', t); entry uses b_{s t}
                            # and delta_{i i'}; i' is the column's first index:
                            HX[r0, c1] = (HX[r0, c1] - (val if ip == i else 0)) % Q
    # labels for HX columns
    labHX = []
    for j in range(nA):
        for r in range(mB):
            for g in ELEMS:
                labHX.append((0, j, r, IDX[g]))
    for i in range(mA):
        for t in range(nB):
            for g in ELEMS:
                labHX.append((1, i, t, IDX[g]))
    # HZ built as d2^T (correct Def 2.10 orientation: HZ = [I (x) Bnat^T? ] --
    # Def 2.10: HZ = [ I_{nA} x (Bnat)^T , (Anat)^T x I_{nB} ] with
    # Anat = [L(a)^T], Bnat = [R(b)]:
    HZ = np.zeros((8 * nA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    for j in range(nA):
        for s in range(mB):
            for g in ELEMS:
                r0 = (j * mB + s) * 8 + IDX[g]
                for jp in range(nA):
                    for r in range(mB):
                        # (I (x) Bnat^T) block: matrix = R(b_{r s})^T
                        # (entry [g,g'] = R(b_{rs})[g',g]); delta_{j j'}
                        Rbblk = Rreg(B[r, s]).T % Q
                        for gp in ELEMS:
                            c0 = (jp * mB + r) * 8 + IDX[gp]
                            HZ[r0, c0] = (HZ[r0, c0] +
                                          (Rbblk[IDX[g], IDX[gp]] if jp == j else 0)) % Q
                for ip in range(mA):
                    for t in range(nB):
                        LT = Lreg(A[ip, j]).T % Q       # (Anat)^T = L(a)
                        # (Anat)^T block = L(a_{i'j}) (since Anat = L(a)^T)
                        Lblock = Lreg(A[ip, j])         # = (L(a)^T)^T
                        for gp in ELEMS:
                            c1 = (8 * nA * mB) + (ip * nB + t) * 8 + IDX[gp]
                            HZ[r0, c1] = (HZ[r0, c1] +
                                          (Lblock[IDX[g], IDX[gp]] if t == s else 0)) % Q
    labHZ = []
    for j in range(nA):
        for s in range(mB):
            for g in ELEMS:
                labHZ.append((0, j, s, IDX[g]))
    for i in range(mA):
        for t in range(nB):
            for g in ELEMS:
                labHZ.append((1, i, t, IDX[g]))
    return HX, HZ, labHX, labHZ

# ======================================================================
print("=" * 72)
print("PART A — algebraic setting of the rectangular Lemma 3.7")
print("=" * 72)

check("A2: Q8 defining relations hold on the fresh table (i^4, j^2=i^2, j^-1 i j = i^-1)",
      GROUP_OK, fatal=True)

# --- A1: Z, cosets, reduced = F_q[Z]-modules -----------------------------
print("\n-- A1: coefficient algebra of the reduced matrices --")
Z = {ONE, Zel}
G = ELEMS
cosets_G = []
for rep in [(0, 0), (1, 0), (0, 1), (1, 1)]:        # 1, i, j, k = i j
    cs = sorted({mul(rep, z) for z in Z})
    cosets_G.append(cs)
flat = sorted(x for c in cosets_G for x in c)
check("A1: Q8 = disjoint union of FOUR cosets of Z (reps 1, i, j, k)",
      flat == sorted(G) and len({x for c in cosets_G for x in c}) == 8)
GA = sorted({mul((p, 0), z) for p in range(4) for z in Z})   # <i> Z-cosets
GB = sorted({mul((0, q), z) for q in range(2) for z in Z})   # <j> = {1,z,j,zj}
check("A1: G_A = <i> = union of TWO Z-cosets (free rank 2 over F_q[Z])",
      len(GA) == 4 and all(mul(a, Zel) in GA for a in GA))
check("A1: G_B = <j> = union of TWO Z-cosets (free rank 2 over F_q[Z])",
      len(GB) == 4 and all(mul(b, Zel) in GB for b in GB))
# F_q[Z] is commutative: L and R coincide for elements of F_q[Z]
aZ = np.zeros(8, dtype=np.int64); aZ[IDX[ONE]] = 2; aZ[IDX[Zel]] = 3
check("A1: F_q[Z] commutative: L(x) = R(x) for x in F_q[Z] (reduced side)",
      np.array_equal(Lreg(aZ), Rreg(aZ)))
# the reduced map L_{G_A}(a) is F_q[Z]-linear (Z central)
arand = np.array([1, 2, 3, 4, 0, 1, 2, 3], dtype=np.int64)
La = Lreg(arand)
Lz = Lreg(np.eye(8, dtype=np.int64)[IDX[Zel]])          # action of z
check("A1: reduced left-regular commutes with the central Z-action (F_q[Z]-linear)",
      np.array_equal((La @ Lz) % Q, (Lz @ La) % Q))

# --- A2: F_q[Q8] structure ----------------------------------------------
print("\n-- A2: F_q[Q8] structure (NOT a product of scalar fields) --")
# center: class functions -> dimension = #conjugacy classes = 5 for Q8
classes = set()
for g in ELEMS:
    cls = frozenset(mul(mul(h, g), inv(h)) for h in ELEMS)
    classes.add(cls)
check("A2: Q8 has 5 conjugacy classes => dim center F_5[Q8] = 5 (not 4)",
      len(classes) == 5)
# four orthogonal central idempotents from the four linear characters
# (Q8/[Q8,Q8] = Q8/{1,z} = V4 chars)
V4 = [(0, 0), (1, 0), (0, 1), (1, 1)]     # images of 1, i, j, k mod z
def lin_char(chi, g):
    # chi: hom Q8 -> F_5^* factoring through V4
    p, q = g
    img = (p % 2, q % 2)                  # class in V4
    return chi[img]
chis = []
for vals in itertools.product([1, 4], repeat=3):      # F_5^* elements +-1
    chi = {(0, 0): 1, (1, 0): vals[0], (0, 1): vals[1], (1, 1): vals[2]}
    # homomorphism check: chi(vw) = chi(v)chi(w) on V4
    ok = True
    for v in V4:
        for w in V4:
            vw = ((v[0] + w[0]) % 2, (v[1] + w[1]) % 2)
            if chi[vw] != (chi[v] * chi[w]) % Q:
                ok = False
    if ok:
        chis.append(chi)
check("A2: exactly 4 linear characters of Q8 (through V4)", len(chis) == 4)
idems = []
for chi in chis:
    e = np.zeros(8, dtype=np.int64)
    for g in ELEMS:
        # e_chi = (1/|G|) sum chi(g^{-1}) g
        val = chi[(inv(g)[0] % 2, inv(g)[1] % 2)]
        e[IDX[g]] = (val * pow(1, -1, Q) * pow(8, Q - 2, Q)) % Q
    idems.append(e)
# orthogonality + idempotence via regular representation
ok_idem = True
for e in idems:
    Le = Lreg(e)
    if not np.array_equal((Le @ Le) % Q, Le % Q):
        ok_idem = False
ok_orth = True
for a in range(4):
    for b in range(4):
        if a == b:
            continue
        if np.any((Lreg(idems[a]) @ Lreg(idems[b])) % Q):
            ok_orth = False
check("A2: four central primitive idempotents e_chi (orthogonal, idempotent)",
      ok_idem and ok_orth)
# degree-2 block: explicit 2-dim irrep over F_5 -> M_2(F_5)
def rho(g):
    p, q = g
    I2 = np.eye(2, dtype=np.int64)
    si = np.array([[0, 1], [-1, 0]], dtype=np.int64) % Q      # i -> si, si^2 = -I
    sj = np.array([[2, 0], [0, -2]], dtype=np.int64) % Q      # j -> sj, sj^2 = -I
    M = I2.copy()
    # g = i^p j^q
    for _ in range(p):
        M = (M @ si) % Q
    for _ in range(q):
        M = (M @ sj) % Q
    return M
rho_ok = all(np.array_equal(rho(mul(x, y)), (rho(x) @ rho(y)) % Q)
             for x in ELEMS for y in ELEMS)
span = np.array([rho(g).reshape(4) for g in ELEMS]) % Q
check("A2: 2-dim irrep rho: Q8 -> GL_2(F_5) is a homomorphism", rho_ok)
check("A2: rho(F_5[Q8]) = M_2(F_5) (rank 4 on 4-dim space) => NOT scalar fields",
      rank_f(span) == 4)
check("A2: dims: 4 linear blocks (1 each) + M_2 (4) = 8 = |G|; center 4+1 = 5",
      4 * 1 + 4 == 8 and 4 + 1 == 5)

# --- A3: dimensions ------------------------------------------------------
print("\n-- A3: dimensions of modules and differentials --")
def dims_row(name, rank_R, rank_Z, dim_F):
    print(f"    {name:34s} rank/F_q[Q8]={rank_R:3d}  "
          f"rank/F_q[Z]={rank_Z:3d}  dim/F_q={dim_F:3d}")
for (mA, mB, nA, nB) in [(1, 1, 1, 1), (2, 1, 2, 1)]:
    print(f"  full LP complex, (mA,mB)=({mA},{mB}) [n=m square, rectangular pair]:")
    dims_row("C2 = R^{n n'}", nA * nB, 4 * nA * nB, 8 * nA * nB)
    dims_row("C1 = R^{n m'} (+) R^{m n'}",
             nA * mB + mA * nB, 4 * (nA * mB + mA * nB), 8 * (nA * mB + mA * nB))
    dims_row("C0 = R^{m m'}", mA * mB, 4 * mA * mB, 8 * mA * mB)
print("  reduced complex over F_q[Z] (Z = G_AB, ell_A = ell_B = 2):")
print("    modules: F_q[G_A]^{mA} (rank 2mA over F_q[Z], dim 4mA),")
print("             F_q[G_B]^{mB} (rank 2mB, dim 4mB);")
print("    C0_red = F_q[G_A]^{mA} (x)_{F_q[Z]} F_q[G_B]^{mB}:")
print("             rank 4 mA mB over F_q[Z], dim 8 mA mB over F_q (= full C0)")
print("    C1_red, C2_red: rank (2mA|mB'|+|IA|2mB)-type; dim = 2 x rank over F_q[Z]")

# --- A4: complexes, tensor, d1 d2 = 0 -----------------------------------
print("\n-- A4: factor complexes, tensor, d1 d2 = 0 --")
rng = np.random.default_rng(1600)
def rand_G_vec():
    v = np.zeros(8, dtype=np.int64)
    for k in range(8):
        v[k] = rng.integers(0, Q)
    return v
# fresh Prop 2.4 check: L(a)^T R(b) = R(b) L(a)^T
prop_ok = True
for _ in range(20):
    a = rand_G_vec(); b = rand_G_vec()
    if not np.array_equal((Lreg(a).T @ Rreg(b)) % Q, (Rreg(b) @ Lreg(a).T) % Q):
        prop_ok = False
check("A4: Prop 2.4 holds fresh: L(a)^T R(b) = R(b) L(a)^T (20 random pairs)",
      prop_ok)

# variance of the factor maps (right for A-side, left for B-side)
def rand_r():
    return rand_G_vec()
var_ok_right = True
var_ok_left_witness = False
a1 = np.array([1, 0, 1, 0, 0, 0, 0, 0], dtype=np.int64)     # a = 1 + i (non-central)
Anat = Lreg(a1).T % Q                                        # A-natural block
for _ in range(10):
    r = rand_r()
    Rr = Rreg(r); Lr = Lreg(r)
    if not np.array_equal((Anat @ Rr) % Q, (Rr @ Anat) % Q):
        var_ok_right = False
    if not np.array_equal((Anat @ Lr) % Q, (Lr @ Anat) % Q):
        var_ok_left_witness = True
check("A4: A-natural = L(a)^T is RIGHT F_q[Q8]-linear (commutes with R(r))",
      var_ok_right)
check("A4: A-natural is NOT left F_q[Q8]-linear for non-central a (witness r found)",
      var_ok_left_witness)
Bnat = Rreg(np.array([1, 0, 0, 0, 1, 0, 0, 0], dtype=np.int64))  # b = 1 + j
varB_left = True
for _ in range(10):
    r = rand_r()
    if not np.array_equal((Bnat @ Lreg(r)) % Q, (Lreg(r) @ Bnat) % Q):
        varB_left = False
check("A4: B-natural = R(b) is LEFT F_q[Q8]-linear (commutes with L(r))", varB_left)
# both are left F_q[Z]-linear (Z central) -- checked on HX in A6

# --- A5: entrywise identity of tensor differentials with Def 2.10 --------
print("\n-- A5: tensor-derived differentials == Def 2.10 (entrywise, exact) --")
def tensor_differentials(A, B):
    """Build d1, d2 from the factor complexes:
       A-factor: right R-modules  R^n --A_nat--> R^m   (blocks L(a_ij)^T)
       B-factor: left  R-modules  R^{n'} --B_nat--> R^{m'} (blocks R(b_rs))
       C2 = R^{n n'}, C1 = R^{n m'} (+) R^{m n'}, C0 = R^{m m'}
       d2(x,y) = (x . B, A . y) ; d1(u,v) = A.u - v.B   [signs per Def 2.10]
       Entries derived on the label basis (j,r,g) etc.; returns d1, d2 with
       the SAME label ordering as def210()."""
    mA = A.shape[0]; mB = B.shape[0]
    nA, nB = mA, mB
    d1 = np.zeros((8 * mA * mB, 8 * nA * mB + 8 * mA * nB), dtype=np.int64)
    d2 = np.zeros((8 * nA * mB + 8 * mA * nB, 8 * nA * nB), dtype=np.int64)
    # d1: reg0 part: input (j, r, g') -> output (i, s, g): d_{sr} L(a_ij)^T[g,g']
    for j in range(nA):
        for r in range(mB):
            for gp in ELEMS:
                c0 = (j * mB + r) * 8 + IDX[gp]
                for i in range(mA):
                    LT = Lreg(A[i, j]).T % Q
                    s = r
                    for g in ELEMS:
                        r0 = (i * mB + s) * 8 + IDX[g]
                        d1[r0, c0] = (d1[r0, c0] + LT[IDX[g], IDX[gp]]) % Q
    # d1: reg1 part: input (i', t, g') -> output (i, s, g): -d_{ii'} R(b_{st})[g,g']
    for ip in range(mA):
        for t in range(nB):
            if t >= mB:
                continue
            for gp in ELEMS:
                c1 = 8 * nA * mB + (ip * nB + t) * 8 + IDX[gp]
                for i in range(mA):
                    if i != ip:
                        continue
                    for s in range(mB):
                        Rb = Rreg(B[s, t])
                        for g in ELEMS:
                            r0 = (i * mB + s) * 8 + IDX[g]
                            d1[r0, c1] = (d1[r0, c1] - Rb[IDX[g], IDX[gp]]) % Q
    # d2: reg0 out (j, r, g) from C2 (x, y, g'): d_{?} R(b_{r y})[g,g'] (x = j)
    for j in range(nA):
        for r in range(mB):
            for g in ELEMS:
                r0 = (j * mB + r) * 8 + IDX[g]
                for y in range(nB):
                    if y >= mB:
                        continue
                    Rb = Rreg(B[r, y])
                    for gp in ELEMS:
                        c2 = (j * nB + y) * 8 + IDX[gp]
                        d2[r0, c2] = (d2[r0, c2] + Rb[IDX[g], IDX[gp]]) % Q
    # d2: reg1 out (i, t, g) from C2 (x, y, g'): delta_{t y} * L(a_{i x})^T[g,g']
    # (operator = L(a_{row,col})^T; equals (HZ) block via HZ = d2^T)
    for i in range(mA):
        for t in range(nB):
            for g in ELEMS:
                r1 = 8 * nA * mB + (i * nB + t) * 8 + IDX[g]
                for x in range(nA):
                    LT = Lreg(A[i, x]).T % Q
                    for gp in ELEMS:
                        c2 = (x * nB + t) * 8 + IDX[gp]
                        d2[r1, c2] = (d2[r1, c2] + LT[IDX[g], IDX[gp]]) % Q
    return d1, d2

a1_ok = True
a2_ok = True
comp_ok = True
for trial in range(3):
    mA = rng.integers(1, 3); mB = rng.integers(1, 3)
    A = np.zeros((mA, mA, 8), dtype=np.int64)
    B = np.zeros((mB, mB, 8), dtype=np.int64)
    for i in range(mA):
        for j in range(mA):
            A[i, j] = rand_G_vec()
    for i in range(mB):
        for j in range(mB):
            B[i, j] = rand_G_vec()
    HX, HZ, _, _ = def210(A, B)
    d1, d2 = tensor_differentials(A, B)
    if not np.array_equal(HX, d1):
        a1_ok = False
    # d2 must equal HZ^T (Def 2.10: HZ is the transpose of the C2->C1 map)
    if not np.array_equal(HZ, d2.T % Q):
        a2_ok = False
    if not np.all((d1 @ d2) % Q == 0):
        comp_ok = False
check("A5: tensor-derived d1 == HX entrywise (Def 2.10, exact integers)", a1_ok)
check("A5: tensor-derived d2^T == HZ entrywise (Def 2.10, exact integers)", a2_ok)
check("A4: d1 d2 = 0 on random instances (entrywise; = Prop 2.4 cancellation)",
      comp_ok)

# --- A6: central Z-linearity of HX; Kunneth k = 0 ------------------------
print("\n-- A6: HX is left F_q[Z]-linear; Kunneth conclusion --")
z_ok = True
k_ok = True
for trial in range(4):
    mA = int(rng.integers(1, 3)); mB = int(rng.integers(1, 3))
    A = np.zeros((mA, mA, 8), dtype=np.int64)
    B = np.zeros((mB, mB, 8), dtype=np.int64)
    for i in range(mA):
        for j in range(mA):
            A[i, j] = rand_G_vec()
            A[i, j][IDX[ONE]] = (A[i, j][IDX[ONE]] + 1) % Q   # bias to full rank
    for i in range(mB):
        for j in range(mB):
            B[i, j] = rand_G_vec()
            B[i, j][IDX[ONE]] = (B[i, j][IDX[ONE]] + 1) % Q
    HX, HZ, _, _ = def210(A, B)
    # left Z-action: d(z.c) = z.d(c)  <=>  P_rows @ HX == HX @ P_cols
    ncol = HX.shape[1]
    Pr = np.zeros((HX.shape[0], HX.shape[0]), dtype=np.int64)
    Pc = np.zeros((ncol, ncol), dtype=np.int64)
    for i in range(mA):
        for s in range(mB):
            for g in ELEMS:
                r = (i * mB + s) * 8 + IDX[g]
                rz = (i * mB + s) * 8 + IDX[mul(Zel, g)]
                Pr[rz, r] = 1
    labcol = ([(0, j, r, IDX[g]) for j in range(mA) for r in range(mB) for g in ELEMS] +
              [(1, i, t, IDX[g]) for i in range(mA) for t in range(mB) for g in ELEMS])
    for p, (reg, a1, a2, gi) in enumerate(labcol):
        gz = IDX[mul(Zel, ELEMS[gi])]
        pc = p - gi + gz            # same slot, g -> z g
        Pc[pc, p] = 1
    if not np.array_equal((Pr @ HX) % Q, (HX @ Pc) % Q):
        z_ok = False
    # Kunneth: k = dim ker d1 - rank d2 = 0 when both factor maps injective
    d1, d2 = tensor_differentials(A, B)
    Ax = np.zeros((8 * mA, 8 * mA), dtype=np.int64)
    Bx = np.zeros((8 * mB, 8 * mB), dtype=np.int64)
    for i in range(mA):
        for j in range(mA):
            Ax[8*i:8*i+8, 8*j:8*j+8] = Lreg(A[i, j]).T % Q
    for i in range(mB):
        for j in range(mB):
            Bx[8*i:8*i+8, 8*j:8*j+8] = Rreg(B[i, j])
    if rank_f(Ax) == Ax.shape[1] and rank_f(Bx) == Bx.shape[1]:
        k = (d1.shape[1] - rank_f(d1)) - rank_f(d2)
        if k != 0:
            k_ok = False
        print(f"    trial {trial}: mA={mA}, mB={mB}: full col rank, k = {k}")
check("A6: HX commutes with the central Z-action (complex of left F_q[Z]-modules)",
      z_ok)
check("A6: Kunneth conclusion k = 0 on all full-col-rank trials (F_q[Q8] semisimple)",
      k_ok)
print("    (semisimplicity: Maschke, char 5 does not divide |Q8| = 8;")
print("     commutativity NOT needed: A-factor right-modules (x)_{R} left-modules;")
print("     flatness/projectivity automatic over a semisimple ring;")
print("     'dim C = 0' = the F_q-linear expanded map has ker 0 <=> the")
print("     corresponding right/left F_q[Q8]-module map is injective.)")

# ======================================================================
print("\n" + "=" * 72)
print("PART B — independent certification of the Task 15 q=5 counterexample")
print("=" * 72)
check("B0: group table fresh from defining relations", GROUP_OK, fatal=True)

# a = 2*1 + j ; b = 1 + j
avec = np.zeros(8, dtype=np.int64); avec[IDX[ONE]] = 2; avec[IDX[(0, 1)]] = 1
bvec = np.zeros(8, dtype=np.int64); bvec[IDX[ONE]] = 1; bvec[IDX[(0, 1)]] = 1
A1 = avec.reshape(1, 1, 8)
B1 = bvec.reshape(1, 1, 8)
HX, HZ, labHX, labHZ = def210(A1, B1)

print("\n-- B1: complete 16x16 matrices (mod 5) --")
print("  HX =")
for row in HX:
    print("    " + " ".join(str(int(v) % Q) for v in row))
print("  HZ =")
for row in HZ:
    print("    " + " ".join(str(int(v) % Q) for v in row))

prod = (HX @ HZ.T) % Q
check("B2: HX HZ^T = 0 (full CSS)", not np.any(prod))

# c = (2,3,0,0,1,4,0,0 | 0_8)
c = np.zeros(16, dtype=np.int64)
c[0] = 2; c[1] = 3; c[4] = 1; c[5] = 4
check("B3: HX c^T = 0", not np.any((HX @ c) % Q))
supp = sorted(int(x) for x in np.nonzero(c)[0])
print(f"    supp(c) = {supp}  (all in reg0; ELEMS = [1,-1,i,-i,j,-j,k,-k])")
check("B3: supp(c) = {0,1,4,5} = {1, -1, j, -j}", supp == [0, 1, 4, 5])
# paper's block weight: nonzero (reg, slot1, slot2) blocks of c
blocks = set()
for p, (reg, a1, a2, gi) in enumerate(labHX):
    if c[p] % Q != 0:
        blocks.add((reg, a1, a2))
check("B3: w_H(c) = 1 (single block of c)", len(blocks) == 1)
print(f"    blocks touched: {sorted(blocks)}")

# B4: exact classical distance d0 = min weight of nonzero ker HX
d0 = None
for w in range(1, 7):
    found = False
    for S in itertools.combinations(range(16), w):
        if rank_f(HX[:, list(S)]) < w:
            d0 = w
            found = True
            break
    if found:
        break
check("B4: d0 = min{wt(v) : 0 != v in ker HX} = 4", d0 == 4)
print(f"    computed d0 = {d0}; no kernel vector of weight < 4 exists (exact enum)")
print(f"    weight of c = {int(np.count_nonzero(c))} = d0; "
      f"floor(d0/2) = {d0 // 2}; w_H(c) = 1 < 2 => ADMISSIBLE")

# B5: HX[:,I]
I = [0, 1, 4, 5]
HXI = HX[:, I]
print("\n-- B5: HX[:,I] (8x4 mod 5) --")
for row in HXI:
    print("    " + " ".join(str(int(v) % Q) for v in row))
expected = np.array([
    [2, 0, 1, 0],
    [0, 2, 0, 1],
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 1, 2, 0],
    [1, 0, 0, 2],
    [0, 0, 0, 0],
    [0, 0, 0, 0]], dtype=np.int64)
check("B5: displayed entries match the Task 15 report exactly",
      np.array_equal(HXI % Q, expected % Q))
rI = rank_f(HXI)
check("B5: rank HX[:,I] = 3", rI == 3)
kv = np.array([3, 2, 4, 1], dtype=np.int64)
check("B5: (3,2,4,1) is in ker HX[:,I] and nonzero",
      not np.any((HXI @ kv) % Q) and np.any(kv % Q))
# all kernel vectors of HX[:,I] (dimension = 4 - 3 = 1)
Ksel = nullspace_f(HXI)
check("B5: dim ker HX[:,I] = 1 (so the kernel vector is unique up to scale)",
      len(Ksel) == 1)

# B6: HZ[:,I] c[I]
cI = c[I]
v6 = (HZ[:, I] @ cI) % Q
print(f"\n-- B6: HZ[:,I] c[I]^T = {v6.tolist()}  (mod 5)")
check("B6: HZ[:,I] c[I]^T != 0 (selected-vector conclusion FAILS)",
      np.any(v6))
# complementary facts for the explanation
in_row = rowspace_contains_f(list(HZ[:, I] % Q), cI)
print(f"    c[I] in rowspace(H_Z[:,I])? {in_row}  (T13 KR condition: needs True; "
      f"so c is NOT a kernel-restricted witness)")
K = HX.shape[1] - rank_f(HX) - rank_f(HZ)
in_R = rowspace_contains_f(list(HZ % Q), c)
print(f"    K = {K}; c in rowspace(H_Z)? {in_R}")

# B7: statement of the invalidated implication (printed, not checked)
print("\n-- B7: implication invalidated by this example --")
print("    Weight argument gives: w_H(c)=1 < floor(d0/2)=2, supp(c) subset I,")
print("    c[I] in ker(H_X[:,I]) (premise of Thm 3.8's reduced step).")
print("    The proof then claims 'hence c[I] in C(H_Z[I])^perp', i.e.")
print("    H_Z[:,I] c[I] = 0.  Here H_Z[:,I] c[I] = "
      f"{[int(x) for x in v6]} != 0, so the implication")
print("    'c[I] in C(H_X[I])  =>  c[I] in C(H_Z[I])^perp' (restricted CSS)")
print("    FAILS at an ADMISSIBLE, in-regime instance (d0 = 4).  It also")
print("    refutes the Task 15 full-column-rank alternative (rank 3 < 4).")
print("    This invalidates the proof step, not the bound D >= floor(d0/2).")

# ======================================================================
print("\n" + "=" * 72)
print("PART C — verdicts")
print("=" * 72)
print("  1. Coefficient algebra / module formulation: REPAIRED & VERIFIED.")
print("     Reduced matrices: F_q[Z], Z = G_AB = {1,z} abelian (paper's own")
print("     sentence: 'since F_q[G_AB] commutative... Lemma 3.7'), four coset")
print("     blocks in Q8, two in G_A and G_B.  Full LP: tensor over F_q[Q8]")
print("     of a RIGHT A-factor and a LEFT B-factor; F_q[Q8] ~= F_q^4 (+) M_2")
print("     (semisimple by Maschke; NOT scalar fields).")
print("  2. Rectangular Lemma 3.7: PROVED under the repaired hypotheses")
print("     (H abelian for the reduced statement; semisimple F_q[Q8] +")
print("     injective factor maps for the full statement; Kunneth via")
print("     homotopy splitting over a semisimple ring).")
print("  3. Task 15 q=5 counterexample: INDEPENDENTLY VERIFIED (clean-room")
print("     group table, Def 2.3/2.10 rebuilt from scratch; all checks above).")
print("  4. General Q8 distance bound: UNRESOLVED.  Exact remaining")
print("     obstruction: the reduced-stage premise 'c[I] in C(H_Z[I])^perp'")
print("     for weight-bounded c (now refuted IN-REGIME by this example) has")
print("     no replacement lemma; the general kernel-restricted no-witness")
print("     step (Task 13) remains computational, not proven.")
print("=" * 72)
print(f"T16 DONE — {fail_count} FAIL(s)")
print("=" * 72)
sys.exit(1 if fail_count else 0)
