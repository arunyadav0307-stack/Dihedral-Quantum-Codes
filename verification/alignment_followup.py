#!/usr/bin/env python3
"""Task 12 follow-up: explicit (alpha)/(beta) witnesses, mixed-support structural
comparison, regime/vacuity data. Loads the library part of alignment_audit.py."""
import sys, itertools
sys.path.insert(0, 'verification')
src = open('verification/alignment_audit.py').read()
cut = src.index('print("=" * 72)')
ns = {}
exec(compile(src[:cut], 'alignment_audit_lib', 'exec'), ns)
globals().update(ns)
import numpy as np

def check(name, cond):
    print(f"  [{'OK ' if cond else 'FAIL'}] {name}")

print("=" * 72)
print("(alpha) — c[I] in C(H_X[I]) but NOT in C(H_Z[I])^perp  (physical reading)")
print("=" * 72)
a = vec_on([(ONE, 1), (MINUS1, 1)])
b = vec_on([(ONE, 1), (MINUS1, 1)])
HX, HZ = build_H(a, b)
d0 = d0_of(a, b)
print(f"  instance: a = 1 + z on <i>, b = 1 + z on <j>, q = {q}; d0 = {d0}; floor(d0/2) = {d0 // 2}")
A_sh, B_sh = extract_blocks_HX(a, b)
cands = find_c(HX, max_blocks=3)
# pick a typical c: first with IB empty, then a mixed one
cA = next(cc for cc in cands if len(I_sets(cc)[1]) == 0 and len(I_sets(cc)[0]) > 0)
IA, IB = I_sets(cA); Ihat = I_scalar(IA, IB)
print(f"  c: support positions {[int(x) for x in np.nonzero(cA)[0]]}, values {[int(v) for v in cA[np.nonzero(cA)]]}")
print(f"     w_H = {w_H(cA)}, IA = {sorted(IA)}, IB = {sorted(IB)}, I-hat = {Ihat}")
res = (HX[:, Ihat] @ cA[Ihat]) % q
check("c[I] in ker(H_X[:,I])  i.e. c[I] in C(H_X[I])", bool(np.all(res == 0)))
prem = rowspace_contains(list(HZ[:, Ihat]), cA[Ihat])
print(f"  c[I] in rowspace(H_Z[:,I])  (the claim 'Hence c[I] in C(H_Z[I])^perp'): {prem}")
check("claim fails: c[I] in C(H_X[I]) but c[I] NOT in C(H_Z[I])^perp", not prem)
print(f"  rank H_X[:,I] = {rank(HX[:, Ihat])}, rank H_Z[:,I] = {rank(HZ[:, Ihat])}, |I| = {len(Ihat)}")
Aug = np.vstack([HZ[:, Ihat], cA[Ihat][None, :]])
print(f"  rank(H_Z[:,I]) = {rank(HZ[:, Ihat])} vs rank([H_Z[:,I]; c[I]]) = {rank(Aug)}  (mismatch => no y exists)")
print(f"  conclusion c in rowspace(H_Z): {rowspace_contains(list(HZ), cA)}")
print(f"  supp(c) subset I-hat (zero-extension identity c = ext(c[I])): "
      f"{set(np.nonzero(cA)[0]).issubset(set(Ihat))}")

print()
print("=" * 72)
print("(beta) — zero-extension implication witness")
print("=" * 72)
first_wit = None
gold = None
for ridx, row in enumerate(HZ):
    ext = np.zeros(16, dtype=np.int64)
    ext[Ihat] = row[Ihat]              # extend row|_I by zeros
    if not rowspace_contains(list(HZ), ext):
        in_ker = bool(np.all((HX @ ext) % q == 0))
        if first_wit is None:
            first_wit = (ridx, ext, in_ker)
            print(f"  witness: v = ext( (H_Z row {ridx})|_I ), I-hat = {Ihat}")
            print(f"    v[I] in rowspace(H_Z[:,I]) by construction: True")
            print(f"    v in rowspace(H_Z): False;  v in ker H_X: {in_ker};  wt(v) = {int(np.count_nonzero(ext))}")
            print(f"    v = {[int(x) for x in ext]}")
        if in_ker and gold is None:
            gold = (ridx, ext)
check("beta-implication refuted on Q8 instance (v[I] in rowspace(H_Z[I]), v not in rowspace(H_Z))",
      first_wit is not None)
if gold:
    print(f"  GOLD: same witness also lies in ker H_X (row {gold[0]})")
else:
    print("  no witness found that also lies in ker H_X (tested all 8 rows)")

print()
print("=" * 72)
print("Structural comparison on a MIXED-support c (IA and IB both nonempty)")
print("=" * 72)
cmix = None
for cc in cands:
    IA2, IB2 = I_sets(cc)
    if len(IA2) > 0 and len(IB2) > 0:
        cmix = cc
        break
if cmix is None:
    print("  no mixed-support c found (unexpected)")
else:
    IA2, IB2 = I_sets(cmix); Ihat2 = I_scalar(IA2, IB2)
    HZI = HZ[:, Ihat2]
    Zb, cols = build_Z_LP(IA2, IB2, A_sh, B_sh)
    print(f"  c: support {[int(x) for x in np.nonzero(cmix)[0]]}, values {[int(v) for v in cmix[np.nonzero(cmix)]]}")
    print(f"     w_H = {w_H(cmix)}, IA = {sorted(IA2)}, IB = {sorted(IB2)}, I-hat = {Ihat2}")
    print(f"  physical restriction H_Z[:,I] : shape {HZI.shape}, rank {rank(HZI)}")
    shp = Zb.shape if Zb.ndim == 2 else Zb.shape
    rk = rank(Zb) if Zb.ndim == 2 else 0
    print(f"  LP-built reduced Z (row-restricted reading): shape {shp}, rank {rk}")
    if Zb.ndim == 2 and Zb.shape == HZI.shape:
        check("matrices equal", bool(np.array_equal(Zb, HZI)))
        check("same rank (necessary for row operations)", rank(Zb) == rank(HZI))
        inB = [r for r in Zb if not rowspace_contains(list(HZI), np.array(r))]
        inP = [r for r in HZI if not rowspace_contains(list(Zb), np.array(r))]
        print(f"  rows of built not in rowspace(physical): {len(inB)}; rows of physical not in rowspace(built): {len(inP)}")
        check("rowspaces differ", len(inB) > 0 or len(inP) > 0)
        if inB:
            print(f"  witness built-row not in rowspace(physical): {[int(x) for x in inB[0]]}")
        if inP:
            print(f"  witness physical-row not in rowspace(built): {[int(x) for x in inP[0]]}")
    else:
        check("shapes differ => not related by row ops / col perms / invertible transform", True)
    premP = rowspace_contains(list(HZI), cmix[Ihat2])
    premL = rowspace_contains(list(Zb), cmix[Ihat2]) if (Zb.ndim == 2 and Zb.size) else False
    concl = rowspace_contains(list(HZ), cmix)
    print(f"  for this c: prem(physical) = {premP}, prem(LP-built) = {premL}, conclusion = {concl}")
    # good/bad rows for this I
    good = sum(1 for row in HZ if all(row[k] % q == 0 for k in range(16) if k not in Ihat2))
    print(f"  rows of H_Z supported on I: {good} of 8 (good rows); {8 - good} bad")

print()
print("=" * 72)
print("Regime / vacuity data")
print("=" * 72)
check(f"d0 <= 2*w_H(c) for all {len(cands)} found nonzero c in ker H_X",
      all(d0 <= 2 * w_H(cc) for cc in cands))
print(f"  exists c in ker H_X with w_H < floor(d0/2) = {d0 // 2}: "
      f"{any(w_H(cc) < d0 // 2 for cc in cands)}")
# premise-true c's and their conclusions
nprem = sum(1 for cc in cands if rowspace_contains(list(HZ[:, I_scalar(*I_sets(cc))]),
                                                   cc[I_scalar(*I_sets(cc))]))
nprem_concl = sum(1 for cc in cands
                  if rowspace_contains(list(HZ[:, I_scalar(*I_sets(cc))]), cc[I_scalar(*I_sets(cc))])
                  and rowspace_contains(list(HZ), cc))
print(f"  c's with premise(physical) true: {nprem}; of those, conclusion true: {nprem_concl}")

# variant with d0=4: do w_H=1 vectors exist?
print()
print("  variant a=1+i, b=1+j (d0=4): small-support kernel vectors and their w_H:")
a4 = vec_on([(ONE, 1), (I, 1)]); b4 = vec_on([(ONE, 1), (Jg, 1)])
HX4, HZ4 = build_H(a4, b4)
d04 = d0_of(a4, b4)
c4 = find_c(HX4, max_blocks=3)
ws = sorted(set(w_H(x) for x in c4))
print(f"    d0 = {d04}, #c (<=3 blocks) = {len(c4)}, distinct w_H values = {ws}")
print(f"    exists c with w_H < floor(d0/2) = {d04 // 2}: {any(w_H(x) < d04 // 2 for x in c4)}")

print()
print("FOLLOW-UP DONE")
