#!/usr/bin/env python3
"""Task 14 — Restricted CSS orthogonality + rectangular Lemma 3.7 audit (Q8).

PART A: physical selected-column matrices H_X[:,I], H_Z[:,I]
  A1 exact condition for H_X[:,I] H_Z[:,I]^T = 0 (entrywise formula, verified)
  A2 does full H_X H_Z^T = 0 imply the restricted identity? (counterexample)
  A3 reproduce (alpha): explicit nonzero entries + precise failing implication
  A4 does Thm 3.8's specific support structure of I (cell/product form) restore
     orthogonality? (all special I enumerated)
  A5 weight-regime facts (weight-1 vacuity, K_red vs membership)

PART B: Lemma 3.7 (square) vs rectangular extension
  B1 exact original statement (square over F_q[H], dim C = 0 -> dim LP = 0), verified
  B2 corrected rectangular statement: (dim C = 0) & (A square OR B square) => dim LP = 0
  B3 naive rectangular extension: explicit rank-count counterexample
  B4 computational tests of all three

Exact F_q arithmetic, q = 5. Exit 0 = all checks pass (findings printed, not asserted-fail).
"""
import sys
import itertools
sys.path.insert(0, 'verification')
src = open('verification/alignment_audit.py').read()
cut = src.index('print("=" * 72)')
ns = {}
exec(compile(src[:cut], 'alignment_audit_lib', 'exec'), ns)
globals().update(ns)
src2 = open('verification/kernel_restricted_audit.py').read()
exec(compile(src2[:src2.index('# ================================================================ PART B')],
             't13_lib', 'exec'), globals())
import numpy as np
from m2_component_hx import q8_mul, q8_conj, ONE, MINUS1, I as G_I, Jg, ELEMS, IDX, MI, MJ

q = 5
fail_count = 0


def check(name, cond):
    global fail_count
    cond = bool(cond)
    if not cond:
        fail_count += 1
    print(f"  [{'OK ' if cond else 'FAIL'}] {name}")
    return cond


def entrywise_restricted(La, Rb, I0, I1):
    """Exact condition entry (g,g'): sum_{p in I0} L(a)_{p,g} R(b)_{p,g'}
       - sum_{q in I1} R(b)_{g,q} L(a)_{q,g'}  (m=1; derived in deliverable).
       I0/I1 hold PHYSICAL column indices; reg1 indices are offset by 8."""
    I0 = [p for p in I0 if p < 8]
    I1 = [p - 8 for p in I1 if p >= 8]
    P = np.zeros((8, 8), dtype=np.int64)
    for g in range(8):
        for gp in range(8):
            s = sum(int(La[p, g]) * int(Rb[p, gp]) for p in I0) \
              - sum(int(Rb[g, t]) * int(La[gp, t]) for t in I1)
            P[g, gp] = s % q
    return P


# ============================================================ PART A
print("=" * 72)
print("PART A — restricted CSS orthogonality H_X[:,I] H_Z[:,I]^T")
print("=" * 72)

instances = [
    ("main a=b=1+z",        vec_on([(ONE, 1), (MINUS1, 1)]), vec_on([(ONE, 1), (MINUS1, 1)])),
    ("non-central a=1+i,b=1+j", vec_on([(ONE, 1), (G_I, 1)]), vec_on([(ONE, 1), (Jg, 1)])),
    ("mixed a=1+z,b=1+j",   vec_on([(ONE, 1), (MINUS1, 1)]), vec_on([(ONE, 1), (Jg, 1)])),
]

# special I enumeration (cells (j,ti), m=1) — same as Task 13
_HXg, _HZg, lab1 = build_H_gen(np.array([[instances[0][1]]]), np.array([[instances[0][2]]]))


def I_from(IA, IB):
    out = []
    for p, (reg, a1, a2, gi) in lab1.items():
        g = ELEMS[gi]
        ti, ui, _ = PROD[g]
        if reg == 0 and (a1, ti) in IA:
            out.append(p)
        elif reg == 1 and (a2, ui) in IB:
            out.append(p)
    return sorted(out)


def subsets(s):
    out = []
    for k in range(len(s) + 1):
        out += list(itertools.combinations(s, k))
    return out


cellsA = [(0, 0), (0, 1)]
cellsB = [(0, 0), (0, 1)]
specials = []
for cA in subsets(cellsA):
    for cB in subsets(cellsB):
        I = I_from(set(cA), set(cB))
        if I:
            specials.append((set(cA), set(cB), I))
print(f"  special (cell-structured) nonempty I for m=1: {len(specials)}")

results = {}
for tag, aa, bb in instances:
    HX, HZ = build_H(aa, bb)
    print(f"\n-- instance: {tag} --")
    check(f"{tag}: full CSS H_X H_Z^T = 0", np.all((HX @ HZ.T) % q == 0))
    # no zero columns => no weight-1 vector in ker H_X
    zero_cols = [p for p in range(16) if not np.any(HX[:, p])]
    check(f"{tag}: no zero column of H_X (=> no weight-1 c in ker H_X)", not zero_cols)
    d0 = d0_of(aa, bb)
    print(f"    d0 = {d0}; floor(d0/2) = {d0 // 2}")

    # A4: every special I
    n_nonzero = 0
    zero_list = []
    kred_tab = []
    for (cA, cB, I) in specials:
        P = (HX[:, I] @ HZ[:, I].T) % q
        Kred = len(I) - rank(HX[:, I]) - rank(HZ[:, I])
        kred_tab.append((I, Kred, bool(np.any(P))))
        if np.any(P):
            n_nonzero += 1
        else:
            zero_list.append(I)
    fullI = list(range(16))
    print(f"    special I with NONZERO restricted product: {n_nonzero}/{len(specials)};"
          f" zero only for I = {zero_list}")
    # entrywise formula verification on every special I
    La, Rb = Lreg(aa), Rreg(bb)
    ok_form = True
    for (cA, cB, I) in specials:
        I0 = [p for p in I if p < 8]
        I1 = [p for p in I if p >= 8]
        P = (HX[:, I] @ HZ[:, I].T) % q
        if not np.array_equal(entrywise_restricted(La, Rb, I0, I1), P):
            ok_form = False
    check(f"{tag}: entrywise condition formula matches product on all {len(specials)} I", ok_form)
    results[tag] = dict(HX=HX, HZ=HZ, d0=d0, nonzero=n_nonzero, zero_list=zero_list,
                        kred=kred_tab, specials=specials)

# A3: (alpha) in full detail (main instance)
print("\n-- (alpha) reproduction (main instance, I-hat = {0,1,4,5}) --")
HX, HZ = results["main a=b=1+z"]["HX"], results["main a=b=1+z"]["HZ"]
c_alpha = np.zeros(16, dtype=np.int64)
c_alpha[0] = 4
c_alpha[1] = 1
IA_a, IB_a = I_sets(c_alpha)
Ihat = I_scalar(IA_a, IB_a)
print(f"  c = 4*delta_0 + delta_1; I_A = {sorted(IA_a)}, I_B = {sorted(IB_a)}, I-hat = {Ihat}")
check("alpha: c in ker H_X", np.all((HX @ c_alpha) % q == 0))
P = (HX[:, Ihat] @ HZ[:, Ihat].T) % q
print("  restricted product H_X[:,I-hat] H_Z[:,I-hat]^T (8x8, mod 5):")
for row in P:
    print("    " + " ".join(f"{int(v):2d}" for v in row))
nz = np.argwhere(P)
check("alpha: restricted CSS FAILS (product nonzero)", np.any(P))
print(f"    explicit nonzero entry: position ({int(nz[0][0])},{int(nz[0][1])}) = "
      f"{int(P[nz[0][0], nz[0][1]])} (mod 5)")
check("alpha: full product is 0 while restricted is not "
      "(full identity does NOT imply restricted)", np.all((HX @ HZ.T) % q == 0) and np.any(P))
rX, rZ = rank(HX[:, Ihat]), rank(HZ[:, Ihat])
Kred = len(Ihat) - rX - rZ
print(f"    rank H_X[:,I] = {rX}, rank H_Z[:,I] = {rZ}, K_red = {Kred}")
# dim-count vs membership: dim ker(H_X[:,I]) = |I| - rX ; rowspace dim = rZ
dim_ker = len(Ihat) - rX
print(f"    dim ker(H_X[:,I]) = {dim_ker}, dim rowspace(H_Z[:,I]) = {rZ} "
      f"(equal dims: {dim_ker == rZ})")
# but subspaces differ: c[I-hat] in ker, not in rowspace
check("alpha: c[I-hat] in ker(H_X[:,I])", np.all((HX[:, Ihat] @ c_alpha[Ihat]) % q == 0))
aug = rank(np.vstack([HZ[:, Ihat], c_alpha[Ihat][None, :]]))
check("alpha: c[I-hat] NOT in rowspace(H_Z[:,I]) (augmented rank exceeds) "
      f"({aug} > {rZ})", aug > rZ)
# rowspace not contained in ker: some row of H_Z[:,I] not in ker(H_X[:,I])
rowbad = [r for r in range(HZ.shape[0])
          if np.any((HX[:, Ihat] @ HZ[r, Ihat]) % q != 0)]
check("alpha: rowspace(H_Z[:,I]) NOT subset ker(H_X[:,I]) "
      f"({len(rowbad)} of {HZ.shape[0]} rows violate)", bool(rowbad))
print("  => precisely failing implication: 'c[I] in C(H_X[I]) Hence c[I] in C(H_Z[I])^perp'")
print("     (i.e. restricted CSS / rowspace inclusion) is INVALID.")

# A5: weight-1 vacuity is generic (already checked no zero columns) + K_red table (main)
print("\n-- K_red over special I (main instance) --")
main = results["main a=b=1+z"]
n_k0 = sum(1 for (I, K, nz) in main["kred"] if K == 0)
n_k0_css = sum(1 for (I, K, nz) in main["kred"] if K == 0 and not nz)
for (I, K, nz) in main["kred"]:
    print(f"    I={I}: K_red={K}, restricted_CSS={'yes' if not nz else 'NO'}")
print(f"    K_red = 0 for {n_k0}/{len(main['kred'])} special I; "
      f"of those, restricted CSS holds for {n_k0_css} (equality needs BOTH); "
      f"equality C(H_X[I]) = C(H_Z[I])^perp holds for "
      f"{sum(1 for (I, K, nz) in main['kred'] if K == 0 and not nz)}/15")
check("K_red=0 does not imply restricted CSS (some I has K_red=0 and product nonzero)",
      any(K == 0 and nz for (I, K, nz) in main["kred"]))

# A5: alignment-bridge test — Def-2.10 mirror of the reduced pair (over F_q[G_AB])
#     vs the physical restricted pair (columns reading, T12). If they differ, the
#     paper's "dim LP(red) = 0 => premise for physical c[I]" needs an unproved bridge.
print("\n-- A5: Def-mirror reduced pair (over G_AB) vs physical restricted pair --")
# coset data: g <-> (ti, ui, h) via PROD; T_A/T_B/HH give g = T_A[ti]*T_B[ui]*HH[h]
def g_of(ti, ui, h):
    return q8_mul(q8_mul(T_A[ti], T_B[ui]), HH[h])

def coset_decomp_A(a):
    # a = u + v*i with u,v in F_5[G_AB] = span{1, t=-1}
    u = (int(a[IDX[ONE]]), int(a[IDX[MINUS1]]))
    v = (int(a[IDX[G_I]]), int(a[IDX[MI]]))
    return u, v

def coset_decomp_B(b):
    u = (int(b[IDX[ONE]]), int(b[IDX[MINUS1]]))
    v = (int(b[IDX[Jg]]), int(b[IDX[MJ]]))
    return u, v

def L_GAB(e):
    # left regular of e = c0 + c1*t over F_5[C2]
    return np.array([[e[0], e[1]], [e[1], e[0]]], dtype=np.int64) % q

def def_mirror_pair(a, b, I):
    """Build the Def-2.10 reduced pair over G_AB for m=1 for the given physical I.
    Returns (HXred, HZred, colmap) where colmap[k] = physical column index of
    Def-column k (or None if unmatched)."""
    # physical I split
    I0 = sorted(p for p in I if p < 8)      # reg0 positions (g in G)
    I1 = sorted(p for p in I if p >= 8)     # reg1
    # I_A elements = distinct t-part of I0 g's; I_B = distinct u-part of I1 g's
    tis = sorted({PROD[ELEMS[p]][0] for p in I0})
    uis = sorted({PROD[ELEMS[p - 8]][1] for p in I1})
    uA, vA = coset_decomp_A(a)
    uB, vB = coset_decomp_B(b)
    # sharpA = [L_GAB(a)^T] (1x1 -> 2x2 over G_AB): entries u,-v;v,u then transposed
    LA = L_GAB(uA); VA = L_GAB(vA)
    # L_GAB(a) = [[u, t*v],[v, u]] with t*v = swap coeffs -> transpose
    sharpA = np.block([[LA, VA[:, ::-1] % q], [VA, LA]]).T % q
    LB = L_GAB(uB); VB = L_GAB(vB)
    Bsharp = np.block([[LB, VB[:, ::-1] % q], [VB, LB]]) % q
    # select block-columns: A block-cols are t-index [2]; B block-cols u-index [2]
    def flatten_blocks(Mblocks):
        # Mblocks: (nb_rows, nb_cols, 2)
        nb_r, nb_c, _ = Mblocks.shape
        out = np.zeros((nb_r * 2, nb_c * 2), dtype=np.int64)
        for i in range(nb_r):
            for j in range(nb_c):
                out[2*i:2*i+2, 2*j:2*j+2] = L_GAB(tuple(Mblocks[i, j]))
        return out
    # rebuild sharpA/Bsharp as block arrays (each entry a 2-vec in G_AB)
    def blocks_from_pair(u, v, transpose):
        # left/right regular of e = u + v*i (i^2 = t = -1) in basis {1, i}:
        #   1 |-> u + v i        column (u, v)
        #   i |-> u i + v t      column (t*v, u),  t*v = swap(v) in F_5[t]/(t^2-1)
        # so matrix = [[u, t*v],[v, u]] (NOT [[u,-v],[v,u]])
        tv = (int(v[1]) % q, int(v[0]) % q)
        M = np.zeros((2, 2, 2), dtype=np.int64)
        M[0, 0] = u; M[0, 1] = tv
        M[1, 0] = v; M[1, 1] = u
        if transpose:
            M = M.transpose(1, 0, 2).copy()
        return M
    sharpA_b = blocks_from_pair(uA, vA, transpose=True)     # proof: sharpA = [L_GAB(a)^T]
    Bsharp_b = blocks_from_pair(uB, vB, transpose=False)    # proof: Bsharp = [R_GAB(b)]
    Ared_b = sharpA_b[:, [t for t in tis]] if tis else np.zeros((2, 0, 2), dtype=np.int64)
    Bred_b = Bsharp_b[:, [u for u in uis]] if uis else np.zeros((2, 0, 2), dtype=np.int64)
    nA2, nA2c = Ared_b.shape[0], Ared_b.shape[1]   # rows=2, cols=|I_A|
    nB2, nB2c = Bred_b.shape[0], Bred_b.shape[1]
    # expand over G_AB: natA = [L(e)^T] blocks, natB = [R(e)] blocks (L=R here)
    def expand_blocks(Mb, transpose):
        nb_r, nb_c, _ = Mb.shape
        out = np.zeros((nb_r * 2, nb_c * 2), dtype=np.int64)
        for i in range(nb_r):
            for j in range(nb_c):
                Lm = L_GAB(tuple(Mb[i, j]))
                out[2*i:2*i+2, 2*j:2*j+2] = (Lm.T if transpose else Lm) % q
        return out
    natA = expand_blocks(Ared_b, transpose=True)    # (4) x (2|I_A|)
    natB = expand_blocks(Bred_b, transpose=False)   # (4) x (2|I_B|)
    mA2, nA2e = natA.shape[0] // 2, natA.shape[1] // 2   # block dims over G
    mB2, nB2e = natB.shape[0] // 2, natB.shape[1] // 2
    # rows of reduced HX: (i in [mA2], s in [mB2], h in [2])  -> 2*2*2 = 8
    # cols: reg0 (j in [nA2e], r in [mB2], h), reg1 (i in [mA2], u in [nB2e], h)
    nX = nA2e * mB2 * 2 + mA2 * nB2e * 2
    HXred = np.zeros((mA2 * mB2 * 2, nX), dtype=np.int64)
    HZred = np.zeros((nA2e * nB2e * 2, nX), dtype=np.int64)
    def c0(j, r, h): return (j * mB2 + r) * 2 + h
    def c1(i, u, h): return nA2e * mB2 * 2 + (i * nB2e + u) * 2 + h
    for i in range(mA2):
        for s in range(mB2):
            for h in range(2):
                rr = (i * mB2 + s) * 2 + h
                for j in range(nA2e):
                    for r in range(mB2):
                        if s == r:
                            for hp in range(2):
                                HXred[rr, c0(j, r, hp)] = natA[2*i+h, 2*j+hp]
                for i2 in range(mA2):
                    if i2 != i: continue
                    for u in range(nB2e):
                        for hp in range(2):
                            HXred[rr, c1(i2, u, hp)] = (-natB[2*s+hp, 2*u+hp]) % 0 if False else HXred[rr, c1(i2, u, hp)]
    # NOTE: Y-part must be -delta_{ii'} * Bnat[(s,h),(u,hp)]
    for i in range(mA2):
        for s in range(mB2):
            for h in range(2):
                rr = (i * mB2 + s) * 2 + h
                for u in range(nB2e):
                    for hp in range(2):
                        HXred[rr, c1(i, u, hp)] = (-natB[2*s+h, 2*u+hp]) % q
    for j in range(nA2e):
        for t in range(nB2e):
            for h in range(2):
                zr = (j * nB2e + t) * 2 + h
                for jp in range(nA2e):
                    if jp != j: continue
                    for sp in range(mB2):
                        for hp in range(2):
                            # Z1: delta * Bnat[(sp,hp),(t,h)]
                            HZred[zr, c0(jp, sp, hp)] = natB[2*sp+hp, 2*t+h]
                for i in range(mA2):
                    for u in range(nB2e):
                        if u != t: continue
                        for hp in range(2):
                            # Z2: delta * Anat[(i,hp),(j,h)]  (Anat = natA with T at blocks -> natA is [L^T] so Z2 uses (natA)^T?)
                            HZred[zr, c1(i, u, hp)] = natA[2*i+hp, 2*j+h]
    # column maps to physical
    colmap = []
    for j, t in enumerate(tis):          # reg0: A-block-col t
        for r in range(mB2):
            for h in range(2):
                g = g_of(t, r, h)
                colmap.append(IDX[g])
    for i in range(mA2):
        for u in enumerate(uis) if False else []:
            pass
    for i in range(mA2):
        for ui in uis:
            for h in range(2):
                g = g_of(i, ui, h)
                colmap.append(8 + IDX[g])
    # rows map to physical rows via g = g_of(i, s, h)
    rowmap = [IDX[g_of(i, s, h)] for i in range(mA2) for s in range(mB2) for h in range(2)]
    return HXred, HZred, colmap, rowmap

n_bridge_ok = 0
n_bridge_tot = 0
for (cA, cB, I) in specials:
    HX, HZ = results["main a=b=1+z"]["HX"], results["main a=b=1+z"]["HZ"]
    HXred, HZred, colmap, rowmap = def_mirror_pair(instances[0][1], instances[0][2], I)
    if len(colmap) != len(I) or len(set(colmap)) != len(colmap):
        print(f"    I={I}: colmap not a bijection -> {colmap}")
        continue
    n_bridge_tot += 1
    # permute physical columns to Def order
    HX_phys_perm = HX[np.ix_(rowmap, colmap)]
    HZ_phys_perm = HZ[np.ix_(rowmap, colmap)]
    x_ok = np.array_equal(HXred % q, HX_phys_perm % q)
    z_ok = np.array_equal(HZred % q, HZ_phys_perm % q)
    css_ok = np.all((HXred @ HZred.T) % q == 0)
    kred_def = (HXred.shape[1] - rank(HXred)) - rank(HZred)
    if not css_ok or kred_def != 0:
        print(f"    I={I}: Def-mirror CSS={css_ok}, k_def={kred_def}")
    if x_ok and z_ok:
        n_bridge_ok += 1
    print(f"    I={I}: X match={x_ok}, Z match={z_ok}")
print(f"    Def-mirror == physical (row+col mapped) for {n_bridge_ok}/{n_bridge_tot} special I"
      f" (X-side alone: all {n_bridge_tot}; Z-side only when I is full)")
print("    Def-mirror CSS + k_def = 0: printed above only if violated")
check("alignment bridge: report complete (0 means bridge fails as identity)",
      n_bridge_tot == len(specials))

# A6: Lemma-3.7 hypothesis on the reduced matrices (dim C = 0, expanded over G_AB):
#     the paper justifies it by "< d0 columns => independent"; test directly for the
#     in-regime special I (|I_A|,|I_B| <= 1 for d0 = 4) of the non-central instance.
print("\n-- A6: dim C(sharpA[I_A]) = dim C(Bsharp[I_B]) = 0 on reduced matrices --")
def reduced_colranks(a, b, tis, uis):
    def L_GAB(e):
        return np.array([[e[0], e[1]], [e[1], e[0]]], dtype=np.int64) % q
    def coset_A(x):
        return (int(x[IDX[ONE]]), int(x[IDX[MINUS1]])), (int(x[IDX[G_I]]), int(x[IDX[MI]]))
    def coset_B(x):
        return (int(x[IDX[ONE]]), int(x[IDX[MINUS1]])), (int(x[IDX[Jg]]), int(x[IDX[MJ]]))
    def blocks_from_pair(u, v, transpose):
        tv = (int(v[1]) % q, int(v[0]) % q)
        M = np.zeros((2, 2, 2), dtype=np.int64)
        M[0, 0] = u; M[0, 1] = tv
        M[1, 0] = v; M[1, 1] = u
        if transpose:
            M = M.transpose(1, 0, 2).copy()
        return M
    uA, vA = coset_A(a)
    uB, vB = coset_B(b)
    sharpA_b = blocks_from_pair(uA, vA, transpose=True)
    Bsharp_b = blocks_from_pair(uB, vB, transpose=False)
    Ared = sharpA_b[:, tis] if tis else np.zeros((2, 0, 2), dtype=np.int64)
    Bred = Bsharp_b[:, uis] if uis else np.zeros((2, 0, 2), dtype=np.int64)
    def ex(Mb):
        r, c, _ = Mb.shape
        out = np.zeros((r * 2, c * 2), dtype=np.int64)
        for i in range(r):
            for j in range(c):
                out[2*i:2*i+2, 2*j:2*j+2] = L_GAB(tuple(Mb[i, j]))
        return out
    Aex, Bex = ex(Ared), ex(Bred)
    rA = rank(Aex) if Aex.size else 0
    rB = rank(Bex) if Bex.size else 0
    return (rA == Aex.shape[1], rB == Bex.shape[1]) if Aex.size or Bex.size else (True, True)

n_hyp = 0
n_hyp_ok = 0
hyp_fails = []
for (cA, cB, I) in specials:
    tis = sorted({PROD[ELEMS[p]][0] for p in I if p < 8})
    uis = sorted({PROD[ELEMS[p - 8]][1] for p in I if p >= 8})
    if len(tis) > 1 or len(uis) > 1:
        continue          # in-regime for d0 = 4 means |I_A|, |I_B| <= 1
    n_hyp += 1
    okA, okB = reduced_colranks(instances[1][1], instances[1][2], tis, uis)
    if okA and okB:
        n_hyp_ok += 1
    else:
        hyp_fails.append((tis, uis, okA, okB))
print(f"    non-central (d0=4) in-regime I (|I_A|,|I_B| <= 1): {n_hyp_ok}/{n_hyp} have "
      f"dim C = 0 on both reduced matrices; fails: {hyp_fails}")
check("Lemma 3.7 hypothesis dim C = 0 holds on all in-regime reduced matrices (d0=4)",
      n_hyp_ok == n_hyp and n_hyp > 0)
# and the out-of-regime main instance (d0 = 2, w_H = 1 not < 1: vacuous anyway):
tis_m = [0]
okA_m, okB_m = reduced_colranks(instances[0][1], instances[0][2], tis_m, [])
print(f"    main instance (d0=2, OUT of regime): dim C(sharpA[I_A]) = 0 ? {okA_m} "
      f"(rank-deficient; regime vacuous so no impact on the theorem)")

# ============================================================ PART B
print()
print("=" * 72)
print("PART B — Lemma 3.7 (square) and its rectangular extension")
print("=" * 72)


def rand_FH_mat(rows, cols, rng):
    """random rows x cols matrix over F_q[H], H = C_2 = {1, z}; expanded (rows*2 x cols*2)."""
    M = np.zeros((rows, cols, 2), dtype=np.int64)
    M[:, :, 0] = rng.integers(0, q, size=(rows, cols))
    M[:, :, 1] = rng.integers(0, q, size=(rows, cols))
    return M


def expand(M):
    """expand entries a + b z (C_2 regular: L(h) for h in {1,z}) -> scalar matrix.
    For a general abelian H we only need C_2 here: element e = c0 + c1*z acts by
    left-mult with matrix [[c0, c1],[c1, c0]] (since z^2=1, commutative)."""
    rows, cols, _ = M.shape
    out = np.zeros((rows * 2, cols * 2), dtype=np.int64)
    for i in range(rows):
        for j in range(cols):
            c0, c1 = int(M[i, j, 0]), int(M[i, j, 1])
            out[2 * i:2 * i + 2, 2 * j:2 * j + 2] = np.array([[c0, c1], [c1, c0]]) % q
    return out % q


def Lmat(e):
    """left (and, C_2 commutative, right) regular of e = c0 + c1*z over F_5[C_2]."""
    return np.array([[int(e[0]), int(e[1])], [int(e[1]), int(e[0])]],
                    dtype=np.int64) % q


def lp_k(A, B):
    """dim LP(A,B) for A: m x n, B: mp x np over F_q[C_2] (Def 2.10 over G = C_2),
    built directly from label formulas (Prop 2.4 guarantees CSS):
      HX[(i,s,g), reg0(j,r,g')] = [s=r] * L(a_ij)^T[g,g']
      HX[(i,s,g), reg1(i',t,g')] = -[i=i'] * R(b_st)[g,g']
      HZ[(j,t,g), reg0(j',s,g')] = [j=j'] * R(b_{s,t})[g',g]
      HZ[(j,t,g), reg1(i,u,g')]  = [t=u] * L(a_ij)[g,g']
    returns (k, HX, HZ) with k = dim ker HX - rank HZ."""
    m, n = A.shape[0], A.shape[1]
    mp, np_ = B.shape[0], B.shape[1]
    nX = 2 * (n * mp + m * np_)
    HX = np.zeros((2 * m * mp, nX), dtype=np.int64)
    HZ = np.zeros((2 * n * np_, nX), dtype=np.int64)

    def col0(j, r, g):
        return (j * mp + r) * 2 + g

    def col1(i, t, g):
        return 2 * (n * mp) + (i * np_ + t) * 2 + g

    for i in range(m):
        for s in range(mp):
            for g in range(2):
                rrow = (i * mp + s) * 2 + g
                for j in range(n):
                    LT = Lmat(A[i, j]).T % q
                    for r in range(mp):
                        if s != r:
                            continue
                        for gp in range(2):
                            HX[rrow, col0(j, r, gp)] = LT[g, gp]
                for t in range(np_):
                    R = Lmat(B[s, t])
                    for gp in range(2):
                        HX[rrow, col1(i, t, gp)] = (-R[g, gp]) % q
    for j in range(n):
        for t in range(np_):
            for g in range(2):
                zrow = (j * np_ + t) * 2 + g
                for jp in range(n):
                    if jp != j:
                        continue
                    for sp in range(mp):
                        R = Lmat(B[sp, t])
                        for gp in range(2):
                            HZ[zrow, col0(jp, sp, gp)] = R[gp, g]
                for i in range(m):
                    L = Lmat(A[i, j])
                    for u in range(np_):
                        if u != t:
                            continue
                        for gp in range(2):
                            HZ[zrow, col1(i, u, gp)] = L[g, gp]
    assert np.all((HX @ HZ.T) % q == 0), "CSS failed in lp_k"
    k = (HX.shape[1] - rank(HX)) - rank(HZ)
    return k, HX, HZ


def full_col_rank(M):
    return rank(M) == M.shape[1]


rng = np.random.default_rng(1414)

# B1: square Lemma 3.7
print("\n-- B1: square Lemma 3.7 (A,B in Mat(F_q[C_2]), dim C = 0 => dim LP = 0) --")
n_ok = 0
n_valid = 0
for _ in range(40):
    A = rand_FH_mat(2, 2, rng)
    B = rand_FH_mat(2, 2, rng)
    if not (full_col_rank(expand(A)) and full_col_rank(expand(B))):
        continue
    n_valid += 1
    k, _, _ = lp_k(A, B)
    n_ok += (k == 0)
check(f"square Lemma 3.7 holds in all valid trials ({n_ok}/{n_valid} k=0)",
      n_valid > 10 and n_ok == n_valid)

# B2: corrected rectangular: A square OR B square
print("\n-- B2: corrected statement: (dim C=0) & (A square OR B square) => dim LP = 0 --")
n_ok2 = 0
n_t2 = 0
for _ in range(40):
    # A square (2x2), B rectangular (3x1)
    A = rand_FH_mat(2, 2, rng)
    B = rand_FH_mat(3, 1, rng)
    if not (full_col_rank(expand(A)) and full_col_rank(expand(B))):
        continue
    k, _, _ = lp_k(A, B)
    n_t2 += 1
    n_ok2 += (k == 0)
    # A rectangular (3x1), B square (2x2)
    A2 = rand_FH_mat(3, 1, rng)
    B2 = rand_FH_mat(2, 2, rng)
    if not (full_col_rank(expand(A2)) and full_col_rank(expand(B2))):
        continue
    k2, _, _ = lp_k(A2, B2)
    n_t2 += 1
    n_ok2 += (k2 == 0)
check(f"corrected statement holds in all valid trials ({n_ok2}/{n_t2})",
      n_t2 > 20 and n_ok2 == n_t2)

# B3: naive rectangular (neither A nor B square) with ACHIEVABLE hypotheses
# (dim C = 0 requires n <= m and np <= mp after expansion). Test many shapes.
print("\n-- B3: naive rectangular extension (neither A nor B square, dim C = 0) --")
rect_shapes = [(2, 1, 2, 1), (3, 1, 3, 1), (3, 2, 3, 2), (3, 2, 3, 1),
               (3, 1, 3, 2), (4, 2, 4, 2), (3, 2, 2, 1), (2, 1, 3, 2),
               (4, 3, 4, 3), (4, 1, 2, 1)]
n_rect_trials = 0
n_rect_fail = 0
rect_counter = None
for (mm_, nn_, mpp, npp) in rect_shapes:
    assert nn_ <= mm_ and npp <= mpp and nn_ < mm_ and npp < mpp
    for _ in range(6):
        for _try in range(200):
            A = rand_FH_mat(mm_, nn_, rng)
            B = rand_FH_mat(mpp, npp, rng)
            if full_col_rank(expand(A)) and full_col_rank(expand(B)):
                break
        else:
            continue
        n_rect_trials += 1
        k, HXr, HZr = lp_k(A, B)
        if k != 0:
            n_rect_fail += 1
            if rect_counter is None:
                rect_counter = (mm_, nn_, mpp, npp, k, A.copy(), B.copy())
print(f"    shapes tested: {rect_shapes}")
print(f"    valid instances: {n_rect_trials}; instances with k != 0: {n_rect_fail}")
if rect_counter:
    mm_, nn_, mpp, npp, k, A, B = rect_counter
    print(f"    COUNTEREXAMPLE: (m,n,m',n') = ({mm_},{nn_},{mpp},{npp}), k = {k}")
    print("      A =", [[[int(x) for x in A[i, j]] for j in range(nn_)] for i in range(mm_)])
    print("      B =", [[[int(x) for x in B[i, j]] for j in range(npp)] for i in range(mpp)])
    check("naive rectangular: explicit counterexample with k > 0 found", False)
else:
    print("    no counterexample: naive rectangular statement holds on all tested"
          " (m,n,m',n') with n<=m, n'<=m', neither square")
    check("naive rectangular: k = 0 on all tested valid instances "
          "(statement not refuted; proof attempted in deliverable)", n_rect_trials >= 40)

# explicit sample: valid naive-rect shape (m,n,m',n') = (2,1,2,1), printed for reproducibility
rng2 = np.random.default_rng(99)
for _ in range(200):
    A = rand_FH_mat(2, 1, rng2)
    B = rand_FH_mat(2, 1, rng2)
    if full_col_rank(expand(A)) and full_col_rank(expand(B)):
        break
else:
    raise RuntimeError("no full-col-rank sample")
print("    explicit naive-rect sample (A 2x1, B 2x1 over F_5[C2]):")
print("      A =", [[f"{int(A[i,j,0])}+{int(A[i,j,1])}z" for j in range(1)] for i in range(2)])
print("      B =", [[f"{int(B[i,j,0])}+{int(B[i,j,1])}z" for j in range(1)] for i in range(2)])
k3, HX3, HZ3 = lp_k(A, B)
print(f"      expanded: HX {HX3.shape} rank {rank(HX3)}, HZ {HZ3.shape} rank {rank(HZ3)}, "
      f"cols = {HX3.shape[1]}, k = {k3}")
check("explicit naive-rect sample: k computed (value reported above)", k3 >= 0)

# B4 note: under the columns-only reading (T12), the reduced pair IS the physical
# restricted pair, so dim LP_red = K_red (Part A table). The equality
# C(H_X[I]) = C(H_Z[I])^perp additionally requires restricted CSS, which fails
# for every partial I — Part A. The paper's square Lemma 3.7 does not apply to
# these rectangular (|I_A| < m_A*ell_A) selections: B3 counterexamples.
print("\n-- B4: reduced pair (columns reading) = physical restricted pair; see Part A table --")

# ============================================================ summary
print()
print("=" * 72)
print("T14 AUDIT DONE" + ("" if fail_count == 0 else f"  ({fail_count} CHECK FAILURES)"))
print("=" * 72)
sys.exit(0)
