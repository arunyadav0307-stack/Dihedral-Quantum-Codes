"""Task 13 validation debug: find first failing characterization trial."""
import sys
import numpy as np
sys.path.insert(0, 'verification')
src = open('verification/alignment_audit.py').read()
exec(src[:src.index('print("=" * 72)')])
src2 = open('verification/kernel_restricted_audit.py').read()
exec(src2[:src2.index('# ================================================================ PART B')])
from itertools import combinations

q = 5
lab1, lab2 = build_H_gen(1)
reg1 = [p for p in range(16) if lab1[p][1] == 0]
reg2 = [p for p in range(16) if lab1[p][1] == 1]
HZ = build_HZ(lab1, lab2, 1)
HX = build_HX(lab1, lab2, 1)
HZt = HZ.T
n = 16
a = [1, 0, 1, 0, 0, 0, 0, 0]
b = a[:]
Las = Lreg(astar(a))
Rb = Rreg(b)

cells = []
seen = set()
for g in ELEMS:
    if g in seen:
        continue
    c = tuple(sorted((g, q8_neg[g]), key=str))
    cells.append(c)
    seen.update(c)


def cg(g):
    return tuple(sorted((g, q8_neg[g]), key=str))


print("cells:", cells, "n =", len(cells))
rng = np.random.default_rng(7)
found = 0
for trial in range(300):
    lam = rng.integers(0, q, size=8)
    r = (HZt @ lam) % q
    ia = rng.choice(2, size=len(cells), p=[0.3, 0.7])
    ib = rng.choice(2, size=len(cells), p=[0.3, 0.7])
    IA = {cells[i] for i in range(len(cells)) if ia[i]}
    IB = {cells[i] for i in range(len(cells)) if ib[i]}
    D1 = np.zeros(n, dtype=np.int64)
    D2 = np.zeros(n, dtype=np.int64)
    for p in reg1:
        D1[p] = 1 if cg(lab1[p][0]) in IA else 0
    for p in reg2:
        D2[p] = 1 if cg(lab2[p][0]) in IB else 0
    Dmat = D1 + D2
    cvec = (Dmat * r) % q
    ok_ker = bool(np.all((HX @ cvec) % q == 0))
    Wl = ((D1 - D2) * lam) % q
    RL = (Rb + Las) % q
    ok_row = bool(in_rowspan(RL, Wl))
    aug = rank_mod(np.vstack([HZ, cvec[None, :]]), q)
    inR = aug == rank_mod(HZ, q)
    if ok_ker != ok_row or (ok_ker and not inR):
        found += 1
        print("FAILING TRIAL", trial)
        print("  lam =", lam, " IA =", sorted(IA), " IB =", sorted(IB))
        print("  c =", list(cvec), " ok_ker?", ok_ker, " ok_row?", ok_row, " c in R?", bool(inR))
        print("  D1 =", list(D1), " D2 =", list(D2), " Wl =", list(Wl))
        print("  r =", list(r))
        print("  HX c =", list((HX @ cvec) % q))
        print("  c[reg1] in rowspace(Rb)?", bool(in_rowspan(Rb, cvec[:8])),
              " c[reg2] in rowspace(Las)?", bool(in_rowspan(Las, cvec[8:])))
        # direct affine-intersection check: lam + kerRL-style
        # theory: c in R iff exists mu: mu - D1 lam in ker Rb, mu - D2 lam in ker Las
        #        iff (D1 lam + ker Rb) ∩ (D2 lam + ker Las) != empty
        #        iff Wl in ker Rb + ker Las
        # check pieces:
        print("  D1*lam =", list((D1 * lam) % q), " D2*lam =", list((D2 * lam) % q))
        kR = nullspace(Rb, q)
        kL = nullspace(Las, q)
        print("  dim kerRb =", kR.shape[1], " dim kerLas =", kL.shape[1])
        # is Wl in kerRb + kerLas?
        sumsp = np.hstack([kR, kL]) if kR.size and kL.size else (kR if kR.size else kL)
        print("  Wl in kerRb+kerLas?", bool(in_rowspan(sumsp.T, Wl)))
        # direct: solve for mu: conditions
        # D1 lam + x1 = D2 lam + x2, x1 in kerRb, x2 in kerLas
        d1l = (D1 * lam) % q
        d2l = (D2 * lam) % q
        # build system: x1 - x2 = d2l - d1l, x1 in kerRb, x2 in kerLas
        # unknown coeffs alpha (dim kerRb), beta (dim kerLas):
        # kR alpha - kL beta = d2l - d1l
        if kR.size and kL.size:
            sysmat = np.hstack([kR, -kL]) % q
            tgt = (d2l - d1l) % q
            s2 = rank_mod(np.vstack([sysmat, tgt[None, :]]), q)
            print("  affine intersect nonempty?", s2 == rank_mod(sysmat, q),
                  " (theory predicts c in R)")
        if found >= 2:
            break
if found == 0:
    print("NO failures with full-G cells")
