#!/usr/bin/env python3
"""T30 PART F — formula pinning for the manuscript's identification theorem.

Deterministic. G = D8, G_A = <r> (4), G_B = <r^2,s> (4), H = <r^2> (2) subset Z(G_B).
l_A*l_B*|H| = 2*2*2 = 8 = |G|.

Coordinate bijection psi: (k,beta,lam) |-> t_k * s_beta * lam^e   (e in {+1,-1} tested)
Reduced A: sharpA[k_r,k_c][mu] = a[t_kc * mu^f * t_kr^{-1}]       (f in {+1,-1} tested)
Reduced B: Bsharp[b_r,b_c][nu] = b[T * nu^g],  T = s_bc^{-1} s_br  (g in {+1,-1} tested)
Expand convention: entry[(k_r,lam_r),(k_c,lam_c)] = M[ (lam_r lam_c^{-1})^p ] (p in {+1,-1})

For each combination check against PHYSICAL in psi-coords:
  A-block:  L(a)^T[psi_r, psi_c]  == expand(sharpA)[(k_r,lam_r),(k_c,lam_c)] * delta_{beta_r,beta_c}
  B-block:  R(b)[psi_r, psi_c]    == expand(I_k (x) Bsharp)  (delta on k, full on beta,lam)
Prints every combination's PASS/FAIL for A and B. The manuscript uses the all-PASS combo.
"""
import itertools
import numpy as np

Q = 3

def gmul(g, h):
    i, t = g
    j, u = h
    return ((i + ((-1) ** t) * j) % 4, (t + u) % 2)

def ginv(g):
    i, t = g
    if t == 0:
        return ((-i) % 4, 0)
    return (i, 1)

ELEMS = [(i, t) for i in range(4) for t in range(2)]
IDX = {g: n for n, g in enumerate(ELEMS)}
N = 8

GA = [(i, 0) for i in range(4)]                      # <r>
GB = [(0, 0), (2, 0), (0, 1), (2, 1)]                # <r^2, s>
H = [(0, 0), (2, 0)]                                 # <r^2>  (central in GB)

t_reps = [(0, 0), (1, 0)]                            # cosets of H in GA
s_reps = [(0, 0), (0, 1)]                            # cosets of H in GB
lA, lB, hN = 2, 2, 2
assert lA * lB * hN == N
# central check
assert all(gmul(gmul(s, hh), ginv(s)) == hh for s in s_reps for hh in H), "H not central in GB"

h_idx = {h: m for m, h in enumerate(H)}

# a in F_q[GA], b in F_q[GB]
a_full = np.zeros(N, dtype=int)
a_full[IDX[(0, 0)]] = 1
a_full[IDX[(1, 0)]] = 2
a_full[IDX[(3, 0)]] = 1                              # a = e + 2r + r^3
b_full = np.zeros(N, dtype=int)
b_full[IDX[(0, 1)]] = 1
b_full[IDX[(2, 0)]] = 1                              # b = s + r^2

def Lreg(v):
    M = np.zeros((N, N), dtype=int)
    for g in ELEMS:
        for h in ELEMS:
            M[IDX[g], IDX[h]] = v[IDX[gmul(g, ginv(h))]]
    return M

def Rreg(v):
    M = np.zeros((N, N), dtype=int)
    for g in ELEMS:
        for h in ELEMS:
            M[IDX[g], IDX[h]] = v[IDX[gmul(ginv(h), g)]]
    return M

L_a, R_b = Lreg(a_full), Rreg(b_full)

def psi(k, beta, lam, e):
    # t_k * s_beta * lam^e
    L = lam if e > 0 else ginv(lam)
    return gmul(t_reps[k], gmul(s_reps[beta], L))

def sharpA_entry(kr, kc, mu, f):
    # a[t_kc * mu^f * t_kr^{-1}]  (mu in H)
    M = mu if f > 0 else ginv(mu)
    return a_full[IDX[gmul(gmul(t_reps[kc], M), ginv(t_reps[kr]))]]

def bsharp_entry(br, bc, nu, g):
    T = gmul(ginv(s_reps[bc]), s_reps[br])           # s_bc^{-1} s_br
    Nn = nu if g > 0 else ginv(nu)
    return b_full[IDX[gmul(T, Nn)]]

def expand_entry(block_entry, kr, lam_r, kc, lam_c, p):
    mu = gmul(lam_r, ginv(lam_c))
    M = mu if p > 0 else ginv(mu)
    return block_entry(M)

results = []
for e, f, g, p in itertools.product((1, -1), repeat=4):
    okA = True
    okB = True
    for kr in range(lA):
        for kc in range(lA):
            for lam_r in H:
                for lam_c in H:
                    for br in range(lB):
                        for bc in range(lB):
                            gr = psi(kr, br, lam_r, e)
                            gc = psi(kc, bc, lam_c, e)
                            if br == bc:
                                phys = L_a.T[IDX[gr], IDX[gc]]
                                red = expand_entry(lambda M: sharpA_entry(kr, kc, M, f),
                                                   kr, lam_r, kc, lam_c, p)
                                if phys != red:
                                    okA = False
                            # B-block: identity on k
                            if kr == kc:
                                physB = R_b[IDX[gr], IDX[gc]]
                                redB = expand_entry(lambda M: bsharp_entry(br, bc, M, g),
                                                    br, lam_r, bc, lam_c, p)
                                if physB != redB:
                                    okB = False
    results.append((e, f, g, p, okA, okB))

print("combo (e,f,g,p) -> A-pass B-pass   [e:psi lam-power, f:sharpA mu-power,")
print(" g:Bsharp nu-power, p:expand power]")
any_both = False
for e, f, g, p, okA, okB in results:
    mark = " <== BOTH" if (okA and okB) else ""
    if okA and okB:
        any_both = True
    print(f"  ({e:+d},{f:+d},{g:+d},{p:+d}) -> A:{'PASS' if okA else 'fail'} B:{'PASS' if okB else 'fail'}{mark}")
print("ALL-PASS combo exists:", any_both)
print("DONE")
