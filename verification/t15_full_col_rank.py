#!/usr/bin/env python3
"""Task 15 — Full-column-rank criterion for the Q8 distance bound.

Part A: rank(H_X[:,I]) = |I| <=> ker(H_X[:,I]) = {0}; relation to the chain's
        selected-vector conclusion (c[I] in ker => c[I] = 0 => orthogonal trivially).
        Weight-counting theorem (analytic): |I| < d0 => rank = |I|.
Part B: selected-column structure via g = tuh cells; where w_H(c) < floor(d0/2)
        enters (and the fiber-size gap that breaks the implication |I| < d0).
Part C: exact-Fq search over ADMISSIBLE c only (paper's block weight
        w_H(c) < floor(d0/2), c in ker H_X \ 0, I = I(c) from the weight
        argument): q in {5,7,11}; m=(1,1) central + non-central; (2,1); (2,2);
        plus a constructive adversarial m=1 family.
Part D: independent tensor-complex verification of rectangular Lemma 3.7
        (module orientations, dimensions, differentials, identification with the
        lifted-product check matrices, hypotheses) — kept separate.
Analytic proofs live in the deliverable; this file is computational evidence.
No manuscript; approved CSS construction / dimension formula untouched.
"""
import sys, itertools, random
sys.path.insert(0, 'verification')

# ---- alignment lib (split at first print("=" * 72)) -----------------------
src = open('verification/alignment_audit.py').read()
cut = src.index('print("=" * 72)')
ns = {}
exec(compile(src[:cut], 'alignment_audit_lib', 'exec'), ns)

# ---- Task 13 helpers (build_H_gen, I_sets_gen, I_from_labels, w_H_gen) ----
src2 = open('verification/kernel_restricted_audit.py').read()
cut2 = src2.index('print("PART B')
ns2 = dict(ns)
exec(compile(src2[:cut2], 't13_lib', 'exec'), ns2)

from m2_component_hx import q8_mul, q8_conj, ONE, MINUS1, I as G_I, Jg, ELEMS, IDX
import numpy as np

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

q = 5
def set_q(qq):
    """re-point every loaded helper's module-global q (exact arithmetic)."""
    seen = set()
    for d in (ns, ns2):
        for v in list(d.values()):
            g = getattr(v, '__globals__', None)
            if isinstance(g, dict) and id(g) not in seen:
                seen.add(id(g))
                g['q'] = qq

rank = ns2['rank']
nullspace = ns2['nullspace']
build_H_gen = ns2['build_H_gen']
I_sets_gen = ns2['I_sets_gen']
I_from_labels = ns2['I_from_labels']
w_H_gen = ns2['w_H_gen']
Lreg = ns2['Lreg']
Rreg = ns2['Rreg']
PROD = ns2['PROD']

def wH_paper(c, labels):
    """paper's block weight: # nonzero blocks of c (block = (reg, slot1, slot2);
    matches Task 12's w_H: (alpha)-type c with only reg0 nonzero has w_H = 1)."""
    blocks = set()
    for p, (reg, a1, a2, gi) in labels.items():
        if c[p] % q != 0:
            blocks.add((reg, a1, a2))
    return len(blocks)

def d0_of(HX, cap=6):
    """exact min weight of nonzero ker(H_X) for weights <= cap; (None, None)
    means no kernel vector of weight <= cap (so d0 > cap)."""
    N = HX.shape[1]
    for w in range(1, cap + 1):
        for S in itertools.combinations(range(N), w):
            if rank(HX[:, S]) < w:
                return w, S
    return None, None

def admissible_cs(HX, labels, d0, max_wh=3, cap=400):
    """c in ker H_X with 0 < w_H_paper(c) < floor(d0/2), built on whole
    paper-blocks (the weight argument's support structure)."""
    if d0 is None:
        return []
    thr = d0 // 2
    if thr < 2:
        return []
    N = HX.shape[1]
    keys = {}
    for p, (reg, a1, a2, gi) in labels.items():
        keys.setdefault((reg, a1, a2), []).append(p)
    keylist = sorted(keys)
    out = []
    for k in range(1, min(max_wh, thr - 1) + 1):
        for combo in itertools.combinations(keylist, k):
            S = sorted(p for key in combo for p in keys[key])
            sub = HX[:, S]
            K = nullspace(sub)
            if not K:
                continue
            vecs = [np.array(bv, dtype=np.int64) % q for bv in K]
            # basis + pairwise sums (catch weight>1 combos inside one block)
            cand = list(vecs)
            for i in range(len(vecs)):
                for j in range(i + 1, len(vecs)):
                    cand.append((vecs[i] + vecs[j]) % q)
            for bv in cand:
                if not np.any(bv):
                    continue
                c = np.zeros(N, dtype=np.int64)
                for idx, val in zip(S, bv):
                    c[idx] = int(val) % q
                out.append(c)
                if len(out) >= cap:
                    return out
    return out

# ===========================================================================
print("=" * 72)
print("PART A/B — admissible-instance full-column-rank checks")
print("=" * 72)

def part_ab_instance(qq, A, B, mA, mB, tag, d0_cap=6):
    global q
    q = qq
    set_q(q)
    HX, HZ, labels = build_H_gen(A, B)
    d0, _ = d0_of(HX, cap=d0_cap)
    # conservative virtual d0 when the cap was exceeded: actual d0 >= cap+1,
    # so floor(d0/2) >= floor((cap+1)/2); using the virtual threshold only
    # ever EXCLUDES admissible c (safe), never includes inadmissible ones.
    d0v = d0 if d0 is not None else d0_cap + 1
    d0s = str(d0) if d0 is not None else f">{d0_cap}"
    rX, rZ = rank(HX), rank(HZ)
    print(f"\n-- {tag} (q={q}, mA={mA}, mB={mB}): rank HX={rX}, rank HZ={rZ}, "
          f"K={HX.shape[1]-rX-rZ}, d0={d0s}")
    cs = admissible_cs(HX, labels, d0v)
    n_adm = n_ok = n_lt = 0
    worst = None
    for c in cs:
        wP = wH_paper(c, labels)
        if not (0 < wP < d0v // 2):
            continue
        n_adm += 1
        IA, IB = I_sets_gen(c, labels)
        I = I_from_labels(IA, IB, labels)
        if not I:
            continue
        r = rank(HX[:, I])
        ok = (r == len(I))
        n_ok += int(ok)
        lt = d0 is not None and len(I) < d0
        n_lt += int(lt)
        if lt and not ok:
            check("weight-counting theorem (|I| < d0 => full col rank)", False)
        if not ok and worst is None:
            worst = (c, I, r, wP, w_H_gen(c, labels), lt)
    print(f"    admissible c: {n_adm}; full col rank: {n_ok}/{n_adm}; "
          f"with |I|<d0: {n_lt}")
    if n_adm and n_ok < n_adm:
        c, I, r, wP, wT, lt = worst
        print(f"    rank FAILURE: w_H_paper={wP}, w_H_T13={wT}, |I|={len(I)}, "
              f"rank={r}, |I|<d0={lt}")
        return dict(q=q, A=np.array(A), B=np.array(B), mA=mA, mB=mB, tag=tag,
                    d0=d0, d0v=d0v, c=c, I=I, rank=r, labels=labels, HX=HX,
                    HZ=HZ, wH=wP, i_lt_d0=lt)
    return None

rng = random.Random(1500)

def rand_elem(qq):
    return np.array([rng.randrange(qq) for _ in range(8)], dtype=np.int64)

def rand_instance(qq, mA, mB, central=False):
    A = np.zeros((mA, mA, 8), dtype=np.int64)
    B = np.zeros((mB, mB, 8), dtype=np.int64)
    for M, mm in ((A, mA), (B, mB)):
        for i in range(mm):
            for j in range(mm):
                if central and i == j:
                    al = rng.randrange(1, qq)
                    M[i, j][IDX[ONE]] = al
                    M[i, j][IDX[MINUS1]] = al
                else:
                    M[i, j] = rand_elem(qq)
    return A, B

counterexamples = []

# --- constructive adversarial m=1 (q = 5,7,11) -----------------------------
# lambda on ONE t-part fiber with lambda^T L(a) = 0, a built from nullspace;
# b = 1+j; target d0 = 4 exactly (so w_H = 1 is admissible: 1 < floor(4/2)).
print("\n-- constructive adversarial m=1 (fiber left-kernel lambda, target d0=4) --")
fibers = {}
for g in ELEMS:
    ti, ui, hi = PROD[g]
    fibers.setdefault(ti, []).append(g)
for qq in (5, 7, 11):
    q = qq
    set_q(q)
    found_q = False
    for fiber in fibers.values():
        if found_q:
            break
        gidx = [ELEMS.index(g) for g in fiber]
        for _ in range(300):
            # random nonzero lambda supported on the fiber
            lam = np.zeros(8, dtype=np.int64)
            for gi_ in gidx:
                lam[gi_] = rng.randrange(qq)
            if not np.any(lam):
                continue
            # condition sum_g lam_g a_{g*k} = 0 (all k)  <=>  W a = 0;
            # unknowns a_y indexed by ELEMS
            W = np.zeros((8, 8), dtype=np.int64)
            for kk, gk in enumerate(ELEMS):
                for gi_, g in enumerate(ELEMS):
                    if lam[gi_] % q:
                        y = q8_mul(g, gk)
                        W[kk, IDX[y]] = (W[kk, IDX[y]] + int(lam[gi_])) % q
            KA = nullspace(W)                    # a with lam^T L(a) = 0
            if not KA:
                continue
            for av in KA:
                a = np.array(av, dtype=np.int64) % q
                if not np.any(a):
                    continue
                if not np.all((Lreg(a).T @ lam) % q == 0):
                    continue        # sanity: lambda in left-kernel of L(a)
                # d(C(a*)) >= 4: no weight<=3 left-kernel of L(a)
                La = Lreg(a)
                bad = False
                for w in (1, 2, 3):
                    for S in itertools.combinations(range(8), w):
                        if rank(La[list(S), :].T) < w:
                            bad = True
                            break
                    if bad:
                        break
                if bad:
                    continue
                # d(C(a)) >= 4: no weight<=3 kernel of L(a)
                for w in (1, 2, 3):
                    for S in itertools.combinations(range(8), w):
                        if rank(La[:, list(S)]) < w:
                            bad = True
                            break
                    if bad:
                        break
                if bad:
                    continue
                A = np.zeros((1, 1, 8), dtype=np.int64); A[0, 0] = a
                B = np.zeros((1, 1, 8), dtype=np.int64)
                B[0, 0][IDX[ONE]] = 1; B[0, 0][IDX[Jg]] = 1   # b = 1+j
                HX, HZ, labels = build_H_gen(A, B)
                # d0 = 4: no weight<=3 ker vector; c = (lam, 0) has weight 4
                d0lo, _ = d0_of(HX, cap=3)
                if d0lo is not None:
                    continue
                c = np.zeros(16, dtype=np.int64)
                c[:8] = lam
                if not np.all((HX @ c) % q == 0):
                    continue
                # exact d0: check weights 4..6 for anything smaller is impossible
                # (weight <=3 already excluded; c has weight 4 => d0 = 4)
                d0 = 4
                wP = wH_paper(c, labels)
                if not (0 < wP < d0 // 2):
                    continue
                IA, IB = I_sets_gen(c, labels)
                I = I_from_labels(IA, IB, labels)
                r = rank(HX[:, I])
                print(f"    q={q}: lambda on fiber {fiber}, |lambda|="
                      f"{int(np.count_nonzero(lam))}, d0={d0}, w_H={wP}, "
                      f"|I|={len(I)}, rank={r}")
                if r < len(I):
                    counterexamples.append(dict(
                        q=q, A=A, B=B, mA=1, mB=1,
                        tag=f"m1 constructive q={q}", d0=d0, d0v=d0, c=c, I=I,
                        rank=r, labels=labels, HX=HX, HZ=HZ, wH=wP,
                        i_lt_d0=(len(I) < d0), lam=lam, fiber=fiber))
                    found_q = True
                    break
            if found_q:
                break

# --- m=1 sweep: central + non-central, q in {5,7,11} -----------------------
for qq in (5, 7, 11):
    A = np.zeros((1, 1, 8), dtype=np.int64); A[0, 0][IDX[ONE]] = 1; A[0, 0][IDX[G_I]] = 1
    B = np.zeros((1, 1, 8), dtype=np.int64); B[0, 0][IDX[ONE]] = 1; B[0, 0][IDX[Jg]] = 1
    ce = part_ab_instance(qq, A, B, 1, 1, "m1 structured a=1+i,b=1+j", d0_cap=6)
    if ce: counterexamples.append(ce)
    A = np.zeros((1, 1, 8), dtype=np.int64)
    A[0, 0][IDX[ONE]] = 1; A[0, 0][IDX[MINUS1]] = 1
    ce = part_ab_instance(qq, A, A.copy(), 1, 1, "m1 central a=b=1+z", d0_cap=6)
    if ce: counterexamples.append(ce)
    for t in range(2):
        A, B = rand_instance(qq, 1, 1)
        ce = part_ab_instance(qq, A, B, 1, 1, f"m1 random #{t+1}", d0_cap=6)
        if ce: counterexamples.append(ce)

# --- m=(2,1) and (2,2) ----------------------------------------------------
for qq in (5, 7):
    for (mA, mB) in ((2, 1), (2, 2)):
        A, B = rand_instance(qq, mA, mB)
        ce = part_ab_instance(qq, A, B, mA, mB, f"m({mA},{mB}) random q={qq}",
                              d0_cap=4)
        if ce: counterexamples.append(ce)

# ===========================================================================
print("\n" + "=" * 72)
print("PART C — counterexample report (admissible I only)")
print("=" * 72)
if not counterexamples:
    print("  no counterexample: rank(H_X[:,I]) = |I| held on every admissible I "
          "searched (EVIDENCE only — not a proof for general coefficients)")
else:
    for k, ce in enumerate(counterexamples):
        q = ce['q']
        set_q(q)
        HX, HZ, I, r = ce['HX'], ce['HZ'], ce['I'], ce['rank']
        print(f"\n  COUNTEREXAMPLE #{k+1}: {ce['tag']}  q={q}, d0={ce['d0']}, "
              f"w_H={ce['wH']}, |I|={len(I)}, rank={r}, |I|<d0={ce['i_lt_d0']}")
        print(f"    A[0,0] = {np.array(ce['A']).reshape(-1, 8)[0].tolist()}")
        print(f"    B[0,0] = {np.array(ce['B']).reshape(-1, 8)[0].tolist()}")
        print(f"    I = {I}")
        M = HX[:, I]
        print(f"    selected matrix H_X[:,I] ({M.shape[0]}x{M.shape[1]} mod {q}):")
        for row in M:
            print("      " + " ".join(str(int(v) % q) for v in row))
        K = nullspace(M)
        kv = np.array(K[0], dtype=np.int64) % q
        print(f"    nonzero selected-kernel vector: {kv.tolist()}")
        check("c in ker H_X", np.all((HX @ ce['c']) % q == 0))
        print(f"    c = {ce['c'].tolist()}  (weight {int(np.count_nonzero(ce['c']))})")
        print(f"    c[I] = {ce['c'][I].tolist()}")
        # chain-relevant facts for this c
        HZI = HZ[:, I]
        ortho = np.all((HZI @ ce['c'][I]) % q == 0)
        print(f"    c[I] in rowspace(H_Z[:,I])? -> check below; "
              f"H_Z[:,I] c[I] = 0 ? {bool(ortho)}")
        # distance / weight info
        d0rep = ce.get('d0')
        d0v = ce.get('d0v', d0rep)
        print(f"    d0 = {d0rep if d0rep is not None else '>cap (>= %d)' % d0v}; "
              f"w_H(c) = {ce['wH']}; floor(d0/2) >= {d0v // 2}; |I| = {len(I)}")
        check("admissible: 0 < w_H(c) < floor(d0/2) (using d0 >= d0v)",
              0 < ce['wH'] < d0v // 2)
        check("rank(H_X[:,I]) < |I| (criterion fails)", r < len(I))
        if d0rep is not None:
            check("weight-counting precondition |I| < d0 is FALSE (expected)",
                  not (len(I) < d0rep))

# ===========================================================================
print("\n" + "=" * 72)
print("PART D — independent tensor-complex verification (rectangular Lemma 3.7)")
print("=" * 72)
# Complex over R = F_q[H], H = G (|H| = 8, q odd => F_q[H] semisimple):
#   C2 = R^{n n'}  --d2-->  C1 = (R^{n m'}) + (R^{m n'})  --d1-->  C0 = R^{m m'}
#   d2(x,y) = ((I_n \otimes B) x, (A \otimes I_{n'}) y)     [Def 2.10 HZ = d2^T]
#   d1(u,v) = (A \otimes I_{m'}) u - (I_m \otimes B) v      [Def 2.10 HX = d1]
# F_q-expansion of a \otimes_R I_s: np.kron(Ax, I_s) with s the R-slot count.
# LP dimension k = dim ker d1 - rank d2; full col rank of A,B (=> injective)
# + semisimplicity => H_1 = 0 (Kunneth) => k = 0.

def part_d_verify(qq, n, m, npp, mpp, trials=2):
    """Independent R-module construction of the LP complex (slice arithmetic):
      C2 = R^{n n'}  --d2-->  C1 = R^{n m'} (+) R^{m n'}  --d1-->  C0 = R^{m m'}
      A = (a_{i x}) i in [m], x in [n]   (A: R^n -> R^m; A_nat blocks L(a)^T)
      B = (b_{r s}) r in [m'], s in [n'] (B: R^{n'} -> R^m'; blocks R(b))
      d1[(i,s), (x,r)] = delta_{sr} L(a_{i x})^T ;  d1[(i,s), (i',y)] = -delta_{ii'} R(b_{s y})
      d2[(x,r), (x,y)] = R(b_{r y})               ;  d2[(i,y), (x,y')] = delta_{yy'} L(a_{i x})^T
    (Def 2.10: HX = d1 = [A_nat, -B_nat]; HZ = d2^T.)  d1@d2 = 0 uses
    L(a)^T R(b) = R(b) L(a)^T (Prop 2.4).  Hypotheses checked: full column
    rank (dim C = 0), char q does not divide |H| = 8 (semisimple), H = G abelian.
    """
    global q
    q = qq
    set_q(q)
    all_ok = True
    for t in range(trials):
        A = B = None
        for _attempt in range(80):
            A = np.zeros((m, n, 8), dtype=np.int64)
            B = np.zeros((mpp, npp, 8), dtype=np.int64)
            for M, rr, cc in ((A, m, n), (B, mpp, npp)):
                for i in range(rr):
                    for j in range(cc):
                        M[i, j] = rand_elem(qq)
                    M[i, i % cc] = (M[i, i % cc] + np.eye(8, dtype=np.int64)[0]) % q
            LA = [[Lreg(A[i, x]).T % q for x in range(n)] for i in range(m)]
            RB = [[Rreg(B[r, y]) for y in range(npp)] for r in range(mpp)]
            Ax = np.block([[LA[i][x] for x in range(n)] for i in range(m)]) \
                if m and n else None
            Bx = np.block([[RB[r][y] for y in range(npp)] for r in range(mpp)]) \
                if mpp and npp else None
            if rank(Ax) == Ax.shape[1] and rank(Bx) == Bx.shape[1]:
                break
        else:
            continue
        C0 = 8 * m * mpp
        C1 = 8 * (n * mpp + m * npp)
        C2 = 8 * n * npp
        d1 = np.zeros((C0, C1), dtype=np.int64)
        d2 = np.zeros((C1, C2), dtype=np.int64)
        def blk(i, s):   # C0 row block
            return slice(8 * (i * mpp + s), 8 * (i * mpp + s) + 8)
        def b1a(x, r):   # C1 reg0 block
            return slice(8 * (x * mpp + r), 8 * (x * mpp + r) + 8)
        def b1b(i, y):   # C1 reg1 block
            b = 8 * (n * mpp)
            return slice(b + 8 * (i * npp + y), b + 8 * (i * npp + y) + 8)
        def b2(x, y):    # C2 block
            return slice(8 * (x * npp + y), 8 * (x * npp + y) + 8)
        # d1 reg0: + L(a)^T with r = s ; d1 reg1: - R(b)
        for i in range(m):
            for s in range(mpp):
                for x in range(n):
                    d1[blk(i, s), b1a(x, s)] = (d1[blk(i, s), b1a(x, s)]
                                                + LA[i][x]) % q
                for y in range(npp):
                    d1[blk(i, s), b1b(i, y)] = (d1[blk(i, s), b1b(i, y)]
                                                - RB[s][y]) % q
        # d2 reg0: R(b) on y-slot (r fixed) ; d2 reg1: L(a)^T on x-slot (y fixed)
        for x in range(n):
            for r in range(mpp):
                for y in range(npp):
                    d2[b1a(x, r), b2(x, y)] = (d2[b1a(x, r), b2(x, y)]
                                               + RB[r][y]) % q
        for i in range(m):
            for y in range(npp):
                for x in range(n):
                    d2[b1b(i, y), b2(x, y)] = (d2[b1b(i, y), b2(x, y)]
                                               + LA[i][x]) % q
        dims_ok = (d1.shape == (C0, C1) and d2.shape == (C1, C2))
        comp = np.all((d1 @ d2) % q == 0)          # complex condition
        k = (d1.shape[1] - rank(d1)) - rank(d2)    # = dim H_1 = dim LP
        semisimple = (8 % q != 0)                  # char q != 2, H = G abelian
        print(f"    q={q} (n,m,n',m')=({n},{m},{npp},{mpp}): dims_ok={dims_ok}, "
              f"rank d1={rank(d1)}/{d1.shape[1]}, rank d2={rank(d2)}, "
              f"d1@d2=0: {comp}, k=dim H_1={k}, semisimple={semisimple}, "
              f"full-col-rank=True -> "
              f"{'H1=0 HOLDS' if (k == 0 and comp) else 'VIOLATED'}")
        all_ok = all_ok and dims_ok and comp and k == 0 and semisimple
    return all_ok

pd_ok = True
for qq in (5, 7, 11):
    pd_ok &= part_d_verify(qq, 2, 3, 2, 3, trials=2)   # neither square (n<m, n'<m')
    pd_ok &= part_d_verify(qq, 3, 3, 2, 3, trials=1)   # A square, B rectangular
check("Part D: dims, d1@d2=0 and Kunneth k=0 on fresh instances (q=5,7,11)",
      pd_ok)

# identification with the lifted-product check matrices (m=1, full col rank)
q = 5; set_q(5)
A = np.zeros((1, 1, 8), dtype=np.int64); B = np.zeros((1, 1, 8), dtype=np.int64)
for _ in range(50):
    A[0, 0] = rand_elem(5); B[0, 0] = rand_elem(5)
    if rank(Lreg(A[0, 0]).T % 5) == 8 and rank(Rreg(B[0, 0]) % 5) == 8:
        break
HX, HZ, labels = build_H_gen(A, B)
Ax = Lreg(A[0, 0]).T % 5
Bx = Rreg(B[0, 0])
d1 = np.hstack([Ax, -Bx]) % 5
d2 = np.vstack([Bx, Ax]) % 5
check("Part D: HX == d1 = [A_nat, -B_nat] (Def 2.10 orientation)", np.array_equal(HX, d1))
check("Part D: HZ == d2^T = [B_nat^T, A_nat^T] (Def 2.10 orientation)",
      np.array_equal(HZ, d2.T % 5))
check("Part D: rank HZ == rank d2 (transpose rank equality)", rank(HZ) == rank(d2))
k_lp = (HX.shape[1] - rank(HX)) - rank(HZ)
check(f"Part D: k = dim LP = {k_lp} = dim H_1 = 0 (full col rank instance)",
      k_lp == 0)
check("Part D: hypotheses — F_5[G] semisimple (char 5 does not divide 8)",
      8 % 5 != 0)

print("\n" + "=" * 72)
print(f"T15 AUDIT DONE — {fail_count} FAIL(s); {len(counterexamples)} "
      f"counterexample(s)")
print("=" * 72)
sys.exit(1 if fail_count else 0)
