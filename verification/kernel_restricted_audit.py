#!/usr/bin/env python3
"""Task 13 — Kernel-restricted zero-extension & distance-proof audit (Q8).

Part B: reproduce alpha/beta from Task 12 with EVERY membership / rank / support check.
Part C: complete search for a witness of
      c != 0, c in ker H_X, supp(c) subset I(c),
      c[I] in rowspace(H_Z[:,I]),  c not in rowspace(H_Z).
Search principle (proved in the deliverable):
      failure  <=>  exists special I and r in R := rowspace(H_Z)
                   with c := D_I r in ker H_X \ R
      (then supp(c) subset I, c[I] = r[I] in pi_I(R), and I(c) subset I,
       so all four hypotheses hold w.r.t. I(c); conversely any witness
       c* arises this way with I = I(c*), which is special by construction.)
For each special I:  K_I = ker(H_X D_I B)  (B = basis of R as columns);
if D_I B lambda notin R for some lambda in K_I -> witness.
Exact arithmetic, q = 5.
"""
import sys, itertools
sys.path.insert(0, 'verification')
src = open('verification/alignment_audit.py').read()
cut = src.index('print("=" * 72)')
ns = {}
exec(compile(src[:cut], 'alignment_audit_lib', 'exec'), ns)
globals().update(ns)
import numpy as np
from m2_component_hx import q8_mul, q8_conj, ONE, MINUS1, I as G_I, Jg, ELEMS, IDX

fail_count = 0
def check(name, cond, fatal=False):
    global fail_count
    cond = bool(cond)
    if not cond:
        fail_count += 1
    print(f"  [{'OK ' if cond else 'FAIL'}] {name}")
    return cond

# ---------------------------------------------------------------- helpers
def Rreg(x):
    """full-G right regular: R(x)_{g,h} = x_{h^{-1} g}  (Def 2.3)"""
    M = np.zeros((8, 8), dtype=np.int64)
    for gi, g in enumerate(ELEMS):
        for hi, h in enumerate(ELEMS):
            M[gi, hi] = x[IDX[q8_mul(q8_conj(h), g)]] % q
    return M

def rowspace_basis(M):
    """independent rows of M (RREF pivot rows) as a (r x N) array"""
    M = np.array(M, dtype=np.int64) % q
    if M.size == 0:
        return M
    R, piv = rref(M)
    if not piv:
        return np.zeros((0, M.shape[1]), dtype=np.int64)
    return R[:len(piv)].copy()

def build_H_gen(A, B):
    """Def 2.10 for square A in Mat_{mA}(Fq[GA]), B in Mat_{mB}(Fq[GB]).
    A,B: (m,m) arrays of length-8 coordinate vectors.
    Column labels (shared by HX and HZ):
      reg0: (j in [nA], r in [mB], g)   pos = (j*mB + r)*8 + IDX[g]
      reg1: (i in [mA], s in [nB], g)   pos = 8*nA*mB + (i*nB + s)*8 + IDX[g]
    Rows of HX: (i,s,g) -> (i*mB+s)*8+IDX[g];  rows of HZ: (j,s,g) -> same formula.
    """
    mA = A.shape[0]; mB = B.shape[0]
    nA, nB = mA, mB                      # square (Thm 3.8: A in Mat_{mA})
    Anat = np.zeros((8 * mA, 8 * mA), dtype=np.int64)
    for i in range(mA):
        for j in range(mA):
            Anat[8 * i:8 * i + 8, 8 * j:8 * j + 8] = Lreg(A[i, j]).T % q
    Bnat = np.zeros((8 * mB, 8 * mB), dtype=np.int64)
    for s in range(mB):
        for t in range(mB):
            Bnat[8 * s:8 * s + 8, 8 * t:8 * t + 8] = Rreg(B[s, t])

    def tgt(a, b, gidx):                 # label (a,b,g) -> linear index
        return (a * mB + b) * 8 + gidx

    # row/col permutation: natural kron index ((a*8+g)*mB + b) -> tgt(a,b,g)
    P = np.zeros(8 * mA * mB, dtype=np.int64)
    for a in range(mA):
        for g in range(8):
            for b in range(mB):
                P[tgt(a, b, g)] = (a * 8 + g) * mB + b

    Xn = np.kron(Anat, np.eye(mB, dtype=np.int64))          # Anat (x) I_mB
    X = Xn[np.ix_(P, P)]                                    # rows+cols to labels
    Y = np.kron(np.eye(mA, dtype=np.int64), Bnat)           # already label-ordered
    HX = np.hstack([X, (-Y) % q]) % q

    Z1 = np.kron(np.eye(mA, dtype=np.int64), Bnat.T % q)    # I (x) Bnat^T : label-ordered
    Z2n = np.kron(Anat.T % q, np.eye(mB, dtype=np.int64))   # Anat^T (x) I
    Z2 = Z2n[np.ix_(P, P)]
    HZ = np.hstack([Z1, Z2]) % q

    assert np.all((HX @ HZ.T) % q == 0), "CSS (Prop 2.9) failed for general builder"
    # column label table
    labels = {}
    pos = 0
    for j in range(nA):
        for r in range(mB):
            for g in ELEMS:
                labels[pos] = (0, j, r, IDX[g]); pos += 1
    for i in range(mA):
        for s in range(nB):
            for g in ELEMS:
                labels[pos] = (1, i, s, IDX[g]); pos += 1
    assert pos == HX.shape[1]
    return HX, HZ, labels

def I_sets_gen(c, labels):
    IA, IB = set(), set()
    for p, (reg, a1, a2, gi) in labels.items():
        if c[p] % q != 0:
            g = ELEMS[gi]; ti, ui, _ = PROD[g]
            if reg == 0:
                IA.add((a1, ti))          # (j, t)
            else:
                IB.add((a2, ui))          # (s, u)
    return IA, IB

def I_from_labels(IA, IB, labels):
    out = []
    for p, (reg, a1, a2, gi) in labels.items():
        g = ELEMS[gi]; ti, ui, _ = PROD[g]
        if reg == 0 and (a1, ti) in IA:
            out.append(p)
        elif reg == 1 and (a2, ui) in IB:
            out.append(p)
    return sorted(out)

def all_special_I(mA, mB):
    labA = [(j, ti) for j in range(mA) for ti in range(2)]
    labB = [(s, ui) for s in range(mB) for ui in range(2)]
    for kA in range(len(labA) + 1):
        for cA in itertools.combinations(labA, kA):
            for kB in range(len(labB) + 1):
                for cB in itertools.combinations(labB, kB):
                    yield set(cA), set(cB)

def w_H_gen(c, labels):
    blocks = set()
    for p, (reg, a1, a2, gi) in labels.items():
        if c[p] % q != 0:
            g = ELEMS[gi]; ti, ui, _ = PROD[g]
            blocks.add((reg, a1, a2, ti, ui))
    return len(blocks)

def search_KR(HX, HZ, labels, mA, mB, tag, show_matrices=False):
    """exhaustive mask-based search; returns witness dict or None"""
    N = HX.shape[1]
    rX, rZ = rank(HX), rank(HZ)
    K = N - rX - rZ
    print(f"  [{tag}] N={N}, rank H_X={rX}, rank H_Z={rZ}, K={K}")
    if K == 0:
        print("    K=0 => rowspace(H_Z) = ker H_X  =>  KR holds trivially (no witness possible)")
        return None
    Bmat = rowspace_basis(HZ).T          # N x rZ, columns basis of R
    rZ = Bmat.shape[1]
    nI = 0
    for (cA, cB) in all_special_I(mA, mB):
        I = I_from_labels(cA, cB, labels)
        if not I:
            continue
        nI += 1
        D = np.zeros(N, dtype=np.int64); D[I] = 1
        M1 = ((HX * D[None, :]) @ Bmat) % q          # H_X D_I B
        lam = nullspace(M1)
        if not lam:
            continue
        Lam = np.array(lam, dtype=np.int64).T        # rZ x d
        DBL = (D[:, None] * (Bmat @ Lam)) % q        # N x d : D_I B lambda_j
        if rank(np.hstack([Bmat, DBL])) <= rZ:
            continue                                 # all land in R -> no failure for this I
        for j in range(DBL.shape[1]):
            cvec = DBL[:, j]
            if rowspace_contains(list(HZ), cvec):
                continue
            # ---- WITNESS found: verify all four hypotheses w.r.t. I(c) ----
            IAc, IBc = I_sets_gen(cvec, labels)
            Ic = I_from_labels(IAc, IBc, labels)
            w = dict(tag=tag, c=cvec, I=I, Ic=Ic, IA=sorted(IAc), IB=sorted(IBc),
                     r=(Bmat @ Lam[:, j]) % q, mA=mA, mB=mB,
                     HX=HX, HZ=HZ, labels=labels, N=N, K=K, rX=rX, rZ=rZ)
            print(f"    WITNESS at special I (|I|={len(I)}) -> verifying w.r.t. I(c) (|I(c)|={len(Ic)}):")
            verify_witness(w)
            if show_matrices:
                print_witness(w)
            return w
    print(f"    checked {nI} special I: NO failure  =>  KR holds for this instance (complete search)")
    return None

def verify_witness(w):
    c, HX, HZ, labels = w['c'], w['HX'], w['HZ'], w['labels']
    Ic = w['Ic']
    check("c != 0", np.any(c % q != 0))
    check("c in ker H_X", np.all((HX @ c) % q == 0))
    supp = set(int(x) for x in np.nonzero(c)[0])
    check(f"supp(c) subset I(c)  (supp={sorted(supp)}, I(c)={Ic})",
          supp.issubset(set(Ic)))
    HZ_Ic = HZ[:, Ic]
    check("c[I(c)] in rowspace(H_Z[:,I(c)])  (premise 3)",
          rowspace_contains(list(HZ_Ic), c[Ic]))
    check("c notin rowspace(H_Z)  (conclusion fails)",
          not rowspace_contains(list(HZ), c))
    # also: does c[I] in rowspace w.r.t. the search-time I? (should hold too)
    check("c[I] in rowspace(H_Z[:,I]) for search-time I",
          rowspace_contains(list(HZ[:, w['I']]), c[w['I']]))
    return True

def print_vec(v):
    return "[" + " ".join(str(int(x)) for x in v) + "]"

def print_witness(w):
    print("  ---- complete data for the witness ----")
    print(f"  instance tag: {w['tag']}   N={w['N']}  K={w['K']}  rank HX={w['rX']} rank HZ={w['rZ']}")
    print(f"  I_A = {w['IA']}   I_B = {w['IB']}")
    print(f"  search-time I = {w['I']}")
    print(f"  I(c)          = {w['Ic']}")
    print(f"  c  = {print_vec(w['c'])}")
    print(f"  r  = {print_vec(w['r'])}   (r in rowspace(H_Z), r|_I = c|_I)")
    mask = np.zeros(w['N'], dtype=np.int64); mask[w['I']] = 1
    print(f"  D_I r = c ?   {np.array_equal((mask * w['r']) % q, w['c'])}")
    print(f"  w_H(c) = {w_H_gen(w['c'], w['labels'])}")
    print("  H_X (complete, rows x cols):")
    for row in w['HX']:
        print("    " + " ".join(f"{int(v):2d}" for v in row))
    print("  H_Z (complete):")
    for row in w['HZ']:
        print("    " + " ".join(f"{int(v):2d}" for v in row))

# ================================================================ PART B
print("=" * 72)
print("PART B — reproduce alpha & beta (q=5, a=b=1+z, HX=[M|-M], HZ=[M|M])")
print("=" * 72)
a = vec_on([(ONE, 1), (MINUS1, 1)])
b = vec_on([(ONE, 1), (MINUS1, 1)])
HX, HZ = build_H(a, b)
d0 = d0_of(a, b)
rX, rZ = rank(HX), rank(HZ)
K = 16 - rX - rZ
print(f"  d0 = {d0}; floor(d0/2) = {d0 // 2}; rank HX = {rX}; rank HZ = {rZ}; K = {K}")
# M = I + F, F[r,c] = 1 iff ELEMS[r] == -ELEMS[c]
Fm = np.zeros((8, 8), dtype=np.int64)
for rr, gr in enumerate(ELEMS):
    for cc, gc in enumerate(ELEMS):
        if q8_mul(MINUS1, gc) == gr:
            Fm[rr, cc] = 1
Mmat = (np.eye(8, dtype=np.int64) + Fm) % q
check("HX == [M | -M] with M = I + F", np.array_equal(HX, np.hstack([Mmat, (-Mmat) % q]) % q))
check("HZ == [M | M]", np.array_equal(HZ, np.hstack([Mmat, Mmat])))

# --- alpha -------------------------------------------------------------
print("\n-- alpha --")
cA = np.zeros(16, dtype=np.int64); cA[0] = 4; cA[1] = 1
IA, IB = I_sets(cA); Ihat = I_scalar(IA, IB)
print(f"  c = {print_vec(cA)}   support={sorted(np.nonzero(cA)[0].tolist())}  values=[4,1]")
print(f"  I_A = {sorted(IA)}  I_B = {sorted(IB)}  I = {Ihat}  w_H(c) = {w_H(cA)}")
check("alpha: c != 0", np.any(cA))
check("alpha: c in ker H_X", np.all((HX @ cA) % q == 0))
suppA = set(int(x) for x in np.nonzero(cA)[0])
check("alpha: supp(c) subset I", suppA.issubset(set(Ihat)))
check("alpha: c[I] in ker(H_X[:,I])  (i.e. c[I] in C(H_X[I]))",
      np.all((HX[:, Ihat] @ cA[Ihat]) % q == 0))
premA = rowspace_contains(list(HZ[:, Ihat]), cA[Ihat])
check("alpha: premise 3 FALSE — c[I] NOT in rowspace(H_Z[:,I])", not premA)
print(f"    rank H_Z[:,I] = {rank(HZ[:, Ihat])}, "
      f"rank [H_Z[:,I]; c[I]] = {rank(np.vstack([HZ[:, Ihat], cA[Ihat][None, :]]))}, |I| = {len(Ihat)}")
conclA = rowspace_contains(list(HZ), cA)
check("alpha: c NOT in rowspace(H_Z)", not conclA)
# restricted-code orthogonality claim: ker(H_X[:,I]) subset rowspace(H_Z[:,I]) ?
kerI = nullspace(HX[:, Ihat])
inter = [v for v in kerI if rowspace_contains(list(HZ[:, Ihat]), v)]
print(f"    dim ker(H_X[:,I]) = {len(kerI)}, rank H_Z[:,I] = {rank(HZ[:, Ihat])}, "
      f"dim(ker(H_X[:,I]) ∩ rowspace(H_Z[:,I])) = {len(inter)}")
check("alpha refutes the restricted-code orthogonality step "
      "(exists c[I] in C(H_X[I]) \\ C(H_Z[I])^perp)",
      len(inter) < len(kerI))
check("alpha is NOT a kernel-restricted witness (premise 3 fails)", not premA)

# --- beta --------------------------------------------------------------
print("\n-- beta --")
v = np.zeros(16, dtype=np.int64); v[Ihat] = HZ[0][Ihat]
print(f"  v = ext((H_Z row 0)|_I) = {print_vec(v)}   wt = {int(np.count_nonzero(v))}")
check("beta: v != 0", np.any(v))
suppv = set(int(x) for x in np.nonzero(v)[0])
check("beta: supp(v) subset I", suppv.issubset(set(Ihat)))
check("beta: v[I] in rowspace(H_Z[:,I])  (premise 3 TRUE)",
      rowspace_contains(list(HZ[:, Ihat]), v[Ihat]))
check("beta: v NOT in rowspace(H_Z)  (conclusion FALSE)",
      not rowspace_contains(list(HZ), v))
inKer = bool(np.all((HX @ v) % q == 0))
print(f"    H_X v = {print_vec((HX @ v) % q)}")
check("beta: v NOT in ker H_X  (kernel hypothesis FAILS)", not inKer)
n_ker_bad = 0   # beta-style candidates (NOT in rowspace(H_Z)) that also lie in ker H_X
n_zero = 0
for ridx in range(HZ.shape[0]):
    vv = np.zeros(16, dtype=np.int64); vv[Ihat] = HZ[ridx][Ihat]
    if not np.any(vv):
        n_zero += 1
        continue
    if rowspace_contains(list(HZ), vv):
        continue                      # in rowspace(H_Z): trivial (R subset ker H_X)
    if np.all((HX @ vv) % q == 0):
        n_ker_bad += 1
check("beta: no nontrivial row-extension with v notin rowspace(H_Z) lies in ker H_X "
      f"(8 rows; {n_zero} zero extensions skipped)", n_ker_bad == 0)
print("  => beta refutes the UNRESTRICTED implication only; it is NOT a "
      "counterexample to the kernel-restricted implication.")

# ================================================================ PART C
print()
print("=" * 72)
print("PART C — complete kernel-restricted search (mask method, all special I)")
print("=" * 72)

witnesses = []

# sanity: m=1 general builder reproduces build_H
A1 = np.array([[a]]); B1 = np.array([[b]])
HXg, HZg, lab1 = build_H_gen(A1, B1)
check("general builder (m=1) reproduces build_H for HX", np.array_equal(HXg, HX))
check("general builder (m=1) reproduces build_H for HZ", np.array_equal(HZg, HZ))
# sanity: m=1 I_sets/I_scalar agree with generated versions
_cc = cA
IAg, IBg = I_sets_gen(_cc, lab1)
check("I_sets_gen agrees with I_sets (m=1)",
      {t for (j, t) in IAg} == IA and {u for (s, u) in IBg} == IB)
check("I_from_labels(I(c)) == I_scalar (m=1)",
      I_from_labels(IAg, IBg, lab1) == Ihat)

# ---- m=1 instance sweep ------------------------------------------------
def v1(pairs):
    return vec_on(pairs)

m1_instances = [
    ("a=1, b=1 (K=0 sanity)",            v1([(ONE, 1)]),                 v1([(ONE, 1)])),
    ("a=1+z, b=1+z (main, analytic)",    v1([(ONE, 1), (MINUS1, 1)]),    v1([(ONE, 1), (MINUS1, 1)])),
    ("a=1+i, b=1+j (non-central)",       v1([(ONE, 1), (G_I, 1)]),       v1([(ONE, 1), (Jg, 1)])),
    ("a=1+z, b=1+j",                     v1([(ONE, 1), (MINUS1, 1)]),    v1([(ONE, 1), (Jg, 1)])),
    ("a=1+i, b=1+z",                     v1([(ONE, 1), (G_I, 1)]),       v1([(ONE, 1), (MINUS1, 1)])),
    ("a=1, b=1+j",                       v1([(ONE, 1)]),                 v1([(ONE, 1), (Jg, 1)])),
    ("a=1+i, b=1",                       v1([(ONE, 1), (G_I, 1)]),       v1([(ONE, 1)])),
    ("a=1-i, b=1+j",                     v1([(ONE, 1), (MI, 1)]),        v1([(ONE, 1), (Jg, 1)])),
    ("a=i, b=j",                         v1([(G_I, 1)]),                 v1([(Jg, 1)])),
    ("a=i, b=1+j",                       v1([(G_I, 1)]),                 v1([(ONE, 1), (Jg, 1)])),
    ("a=1+i+z, b=1+j+z",                 v1([(ONE, 1), (G_I, 1), (MINUS1, 1)]),
                                         v1([(ONE, 1), (Jg, 1), (MINUS1, 1)])),
    ("a=1+i, b=j+z",                     v1([(ONE, 1), (G_I, 1)]),       v1([(Jg, 1), (MINUS1, 1)])),
    ("a=i+z, b=1+j",                     v1([(G_I, 1), (MINUS1, 1)]),    v1([(ONE, 1), (Jg, 1)])),
    ("a=1+i+z, b=1+j",                   v1([(ONE, 1), (G_I, 1), (MINUS1, 1)]), v1([(ONE, 1), (Jg, 1)])),
]
for tag, aa, bb in m1_instances:
    HXg, HZg, lab = build_H_gen(np.array([[aa]]), np.array([[bb]]))
    w = search_KR(HXg, HZg, lab, 1, 1, tag)
    if w:
        witnesses.append(w)

# systematic sign sweep: a = e1*g1 + e2*g2 (g1<g2 in GA), e in {1,-1}; same for b
print("\n-- systematic m=1 sweep: a,b = two-element signed sums on their subgroups --")
GA_list = [ONE, MINUS1, G_I, MI]
GB_list = [ONE, MINUS1, Jg, MJ]
def two_elem(vecs):
    out = []
    for x, y in [(x, y) for i, x in enumerate(vecs) for y in vecs[i + 1:]]:
        for e1 in (1, -1):
            for e2 in (1, -1):
                out.append(v1([(x, e1), (y, e2)]))
    return out
sweep_count = 0
sweep_found = None
for aa in two_elem(GA_list):
    for bb in two_elem(GB_list):
        HXg, HZg, lab = build_H_gen(np.array([[aa]]), np.array([[bb]]))
        if 16 - rank(HXg) - rank(HZg) == 0:
            continue                      # K=0: no witness possible
        sweep_count += 1
        w = search_KR(HXg, HZg, lab, 1, 1,
                      f"sweep a={np.nonzero(aa)[0].tolist()} b={np.nonzero(bb)[0].tolist()}")
        if w:
            sweep_found = w
            witnesses.append(w)
            break
    if sweep_found:
        break
print(f"  sweep: {sweep_count} instances with K>0 tested")

# ---- m >= 2 ------------------------------------------------------------
print("\n-- m >= 2 instances --")
def mat2(blocks):
    """blocks: 2x2 list of coord-vectors"""
    M = np.zeros((2, 2, 8), dtype=np.int64)
    for i in range(2):
        for j in range(2):
            M[i, j] = blocks[i][j]
    return M

z_ = v1([(ONE, 1), (MINUS1, 1)])      # 1+z
i_ = v1([(ONE, 1), (G_I, 1)])         # 1+i
j_ = v1([(ONE, 1), (Jg, 1)])          # 1+j
one_ = v1([(ONE, 1)])
m2_instances = [
    ("mA=2 diag(1+z,1+i) / diag(1+z,1+j)",
     mat2([[z_, np.zeros(8, dtype=np.int64)], [np.zeros(8, dtype=np.int64), i_]]),
     mat2([[z_, np.zeros(8, dtype=np.int64)], [np.zeros(8, dtype=np.int64), j_]])),
    ("mA=2 [[1,i],[0,1]] / [[1,j],[0,1]]",
     mat2([[one_, i_], [np.zeros(8, dtype=np.int64), one_]]),
     mat2([[one_, j_], [np.zeros(8, dtype=np.int64), one_]])),
    ("mA=2 [[1+z,1],[1,1+z]] / [[1+z,1],[1,1+z]]",
     mat2([[z_, one_], [one_, z_]]),
     mat2([[z_, one_], [one_, z_]])),
]
for tag, Am, Bm in m2_instances:
    HXg, HZg, lab = build_H_gen(Am, Bm)
    w = search_KR(HXg, HZg, lab, 2, 2, tag, show_matrices=False)
    if w:
        witnesses.append(w)

# mA=2, mB=1
Am = mat2([[z_, np.zeros(8, dtype=np.int64)], [np.zeros(8, dtype=np.int64), i_]])
Bm = np.array([[j_]])
HXg, HZg, lab = build_H_gen(Am, Bm)
w = search_KR(HXg, HZg, lab, 2, 1, "mA=2 mB=1 diag(1+z,1+i) / (1+j)")
if w:
    witnesses.append(w)

# ---- summary -----------------------------------------------------------
print()
print("=" * 72)
print("PART C SUMMARY")
print("=" * 72)
print(f"  total witnesses found: {len(witnesses)}")
for w in witnesses:
    print(f"   - {w['tag']}: |I(c)|={len(w['Ic'])}, w_H={w_H_gen(w['c'], w['labels'])}, "
          f"K={w['K']}, c={print_vec(w['c'])}")
if witnesses:
    print("\n  printing the FIRST witness in full:")
    print_witness(witnesses[0])


# ================================================================ VALIDATION
print()
print("=" * 72)
print("VALIDATION — search machinery, exact characterization, containment lemma")
print("=" * 72)

# (1) CONTROL: an artificial CSS pair (NOT a Q8 LP code) where a kernel-restricted
#     failure provably exists:  R = span{r}, r = d0+d1+d8+d9;
#     ker H_X := R^perp-ish built so that D_I r = d0+d1 in ker H_X \ R.
print("\n-- control: artificial CSS with a planted failure (search must find it) --")
r_ctrl = np.zeros(16, dtype=np.int64)
r_ctrl[[0, 1, 8, 9]] = 1                       # r in rowspace(H_Z)
# ker H_X := {v : v0=v1, v8=v9}  (dim 14)  contains r and d0+d1
rows_ctrl = []
for k in range(16):
    if k in (0, 1, 8, 9):
        continue
    e = np.zeros(16, dtype=np.int64); e[k] = 1
    rows_ctrl.append(e)                        # e_k, k outside {0,1,8,9}
e0 = np.zeros(16, dtype=np.int64); e0[0] = 1
e1 = np.zeros(16, dtype=np.int64); e1[1] = 1
rows_ctrl.append((e0 - e1) % q)
e8 = np.zeros(16, dtype=np.int64); e8[8] = 1
e9 = np.zeros(16, dtype=np.int64); e9[9] = 1
rows_ctrl.append((e8 - e9) % q)
HXc = np.array(rows_ctrl, dtype=np.int64) % q
HZc = r_ctrl[None, :]
check("control: CSS holds (H_X H_Z^T = 0)", np.all((HXc @ HZc.T) % q == 0))
check("control: r in ker H_X", np.all((HXc @ r_ctrl) % q == 0))
c_ctrl_expected = np.zeros(16, dtype=np.int64); c_ctrl_expected[[0, 1]] = 1
check("control: D_I r = d0+d1 in ker H_X but not in rowspace(H_Z)",
      np.all((HXc @ c_ctrl_expected) % q == 0)
      and not rowspace_contains(list(HZc), c_ctrl_expected))
wctrl = search_KR(HXc, HZc, lab1, 1, 1, "CONTROL artificial CSS")
check("control: search detects the planted failure", wctrl is not None)

# (2) exact m=1 characterization cross-validation:
#     c = D_I HZ^T lambda;  c in ker H_X  <=>  R(b)L(a*) W lambda = 0
#     c in rowspace(H_Z)    <=>  W lambda in ker R(b) + ker L(a*)
#     with W = D1 - D2 (masks of special I).
print("\n-- cross-validate the exact m=1 characterization (random trials) --")
rng = np.random.default_rng(20261214)
def random_vec(supp8):
    v = np.zeros(8, dtype=np.int64)
    for k in supp8:
        v[k] = int(rng.integers(0, q))
    return v
n_trials = 300
ok_ker = ok_R = 0
specials = list(all_special_I(1, 1))
def span_z():
    """random element of span{1, z=-1}: the commuting regime of the main instance"""
    v = np.zeros(8, dtype=np.int64)
    v[IDX[ONE]] = int(rng.integers(0, q))
    v[IDX[MINUS1]] = int(rng.integers(0, q))
    return v
for _ in range(n_trials):
    aa = span_z(); bb = span_z()
    HXt, HZt, _ = build_H_gen(np.array([[aa]]), np.array([[bb]]))
    # masks D1, D2 for a random special I
    cA, cB = specials[int(rng.integers(0, len(specials)))]
    D1 = np.zeros(8, dtype=np.int64); D2 = np.zeros(8, dtype=np.int64)
    for p, (reg, a1, a2, gi) in lab1.items():
        g = ELEMS[gi]; ti, ui, _ = PROD[g]
        if reg == 0 and (a1, ti) in cA:
            D1[gi] = 1
        if reg == 1 and (a2, ui) in cB:
            D2[gi] = 1
    lam = random_vec(range(8))
    Dmat = np.zeros((16, 16), dtype=np.int64)
    Ic = I_from_labels(cA, cB, lab1)
    for p in Ic:
        Dmat[p, p] = 1
    cvec = (Dmat @ (HZt.T @ lam)) % q
    # kernel side
    LHS_ker = bool(np.all((HXt @ cvec) % q == 0))
    Rb = Rreg(bb)
    Las = Lreg(vec_on([(g, aa[IDX[q8_conj(g)]]) for g in ELEMS]))   # L(a*)
    RL = (Rb @ Las) % q
    Wl = (D1 - D2) * lam % q
    RHS_ker = bool(np.all((RL @ Wl) % q == 0))
    ok_ker += (LHS_ker == RHS_ker)
    # rowspace side
    LHS_R = rowspace_contains(list(HZt), cvec)
    S = list(nullspace(Rb)) + list(nullspace(Las))
    RHS_R = rowspace_contains(S, Wl) if S else bool(np.all(Wl % q == 0))
    ok_R += (LHS_R == RHS_R)
check(f"characterization (commuting regime a,b in span{{1,z}}) kernel-equivalence "
      f"holds in all {n_trials} trials", ok_ker == n_trials)
check(f"characterization (commuting regime) rowspace-equivalence holds in all "
      f"{n_trials} trials", ok_R == n_trials)

print("    note: for general supp(a),supp(b) (e.g. b=1+j) the cell-masks do NOT commute"
      " with R(b)/L(a*) and R(b) != R(b)^T, so this exact chain is VALID ONLY in the"
      " commuting regime; the general case is covered by the exhaustive search (Part C),"
      " not by this characterization.")
# (3) containment lemma cross-check: ker(R(b)L(a*)) subset ker R(b) + ker L(a*)
#     for ALL a,b in F_5[GA] x F_5[GB] with both singular (else trivial).
print("\n-- containment lemma: exhaustive over all both-singular (a,b) (q=5, m=1) --")
def all_coords(elems=GA):
    out = []
    for coeffs in itertools.product(range(q), repeat=4):
        v = np.zeros(8, dtype=np.int64)
        for k, g in enumerate(elems):
            v[IDX[g]] = coeffs[k]
        out.append(v)
    return out
def astar(v):
    w = np.zeros(8, dtype=np.int64)
    for g in ELEMS:
        w[IDX[g]] = v[IDX[q8_conj(g)]]
    return w
allA = all_coords()
singA = [(v, Lreg(astar(v)), Lreg(v)) for v in allA if rank(Lreg(v)) < 8]
singB = [(v, Rreg(v)) for v in all_coords(GB) if rank(Rreg(v)) < 8]
print(f"    singular a: {len(singA)} / 625;  singular b: {len(singB)} / 625  "
      f"(pairs tested: {len(singA)*len(singB)})")
n_cont_fail = 0
n_pair_fail = 0
for (va, Las, _La) in singA:
    for (vb, Rb) in singB:
        RL = (Rb @ Las) % q
        kerRL = nullspace(RL)
        if not kerRL:
            continue
        Srows = list(nullspace(Rb)) + list(nullspace(Las))
        bad = [v for v in kerRL if not rowspace_contains(Srows, v)] if Srows else list(kerRL)
        if bad:
            n_cont_fail += 1
            # containment failed -> must run the full W-test for this pair
            HXt, HZt, _ = build_H_gen(np.array([[va]]), np.array([[vb]]))
            w = search_KR(HXt, HZt, lab1, 1, 1, f"lemma-fail pair a={np.nonzero(va)[0].tolist()} b={np.nonzero(vb)[0].tolist()}")
            if w:
                n_pair_fail += 1
                witnesses.append(w)
check(f"containment lemma verified on all {len(singA)*len(singB)} both-singular pairs "
      f"(failures: {n_cont_fail})", n_cont_fail == 0)
check("no kernel-restricted failure on any containment-failing pair (if any)",
      n_pair_fail == 0)

print()
print("VALIDATION DONE")
print("KERNEL-RESTRICTED AUDIT DONE" + ("" if fail_count == 0 else f"  ({fail_count} CHECK FAILURES)"))
sys.exit(0)
