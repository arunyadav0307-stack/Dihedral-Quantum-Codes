#!/usr/bin/env python3
"""M2(Fq)-component of H_Z for LP over Q8, using the approved H_X machinery (S, T, J).

H_Z = [ I_{nA} (x) (B^natural)^T , (natural A)^T (x) I_{nB} ]   (Def 2.10)

Raw component entries are derived from the regular representation and transported by
T to matrix units; then candidate J-twists (on the u=a slot / the w=b slot / both)
are compared entry-wise with the proposed

    H_Z^(5) = [ I_{2nA} (x) Bbar^(5) , Atilde^(5) (x) I_{2nB} ],
    Bbar[(b,beta),(b',mu)] = rho(B[mu,beta])_{b,b'} ,  Atilde[(j,a),(i,a')] = rho(A[i,j])_{a,a'}.

Rows (j,a,b,beta); term1 cols (j',a',b',mu); term2 cols (i,a',b',beta').
Exact arithmetic mod q.
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2_component_hx import (q8_mul, q8_conj, inv, ONE, MINUS1, I, Jg, Kg, MI, MJ, MK,
                             ELEMS, IDX, mat_L, mat_R, rho_mats, find_pr, chi_tab,
                             inv_mat, build_basis, blocks_of, T_matrix, candidates, match)

def vec_g(g):
    v = np.zeros(8, dtype=np.int64); v[IDX[g]] = 1; return v

def iota(x):
    """a^iota = sum x_g g^{-1}"""
    return np.array([x[IDX[inv(g)]] for g in ELEMS], dtype=np.int64) % (10**9)

def analytic_identities(q):
    """Check: (1) R(x)^T = R(x^iota) as 8x8 matrices; (2) rho(x^iota) = J rho(x)^T J^-1;
       (3) rho(x^iota)^T = -J rho(x) J;  (4) J(-J rho J)J^-1 = rho."""
    rhos = rho_mats(q); J = rhos[I]; Jinv = inv_mat(J, q)
    rng = np.random.default_rng(21)
    ok = True
    tests = [vec_g(ONE), vec_g(I), vec_g(Jg), vec_g(Kg)] + \
            [rng.integers(0, q, size=8, dtype=np.int64) for _ in range(4)]
    for x in tests:
        xt = iota(x) % q
        # (1)
        if not np.array_equal(mat_R(x, q).T % q, mat_R(xt, q) % q): ok = False; print("   (1) FAIL")
        # (2)
        rho_x = sum(int(x[i]) * rhos[g] for i, g in enumerate(ELEMS)) % q
        rho_xt = sum(int(xt[i]) * rhos[g] for i, g in enumerate(ELEMS)) % q
        if not np.array_equal(rho_xt, (Jinv @ rho_x.T @ J) % q): ok = False; print("   (2) FAIL")
        # (3)
        if not np.array_equal(rho_xt.T % q, (-J @ rho_x @ J) % q): ok = False; print("   (3) FAIL")
        # (4)
        if not np.array_equal((J @ (-J @ rho_x @ J) @ Jinv) % q, rho_x): ok = False; print("   (4) FAIL")
    return ok

# ---------------- raw H_Z^(5) --------------------------------------------
def raw_HZ5(A, B, q, rhos, S, T):
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    Sinv = inv_mat(S, q); Tinv = inv_mat(T, q)
    def rZ(j, a, b, be):      return (((j*2)+a)*2+b)*nB + be
    def c1(j, a, b, mu):      return (((j*2)+a)*2+b)*mB + mu
    def c2(i, a, b, be):      return 4*nA*mB + (((i*2)+a)*2+b)*nB + be
    H = np.zeros((4*nA*nB, 4*nA*mB + 4*mA*nB), dtype=np.int64)
    # term1: delta_jj' * [R(b_{mu beta})^T] transported  (group-basis transpose!)
    for j in range(nA):
        for be in range(nB):            # row slot beta in [nB] (B's column index)
            for mu in range(mB):        # col slot mu   in [mB] (B's row index)
                bvec = B[mu, be]
                _, _, _, Rodd = blocks_of(bvec, q, S)          # odd block of R(b)
                G = (T @ (Rodd.T % q) @ Tinv) % q              # transport of R(b)^T
                for s in range(4):
                    for sp in range(4):
                        if G[s, sp] % q == 0: continue
                        a, b = s//2, s % 2; ap, bp = sp//2, sp % 2
                        H[rZ(j, a, b, be), c1(j, ap, bp, mu)] = \
                            (H[rZ(j, a, b, be), c1(j, ap, bp, mu)] + G[s, sp]) % q
    # term2: L(a_{ij}) transported * delta_{beta,beta'}
    for i in range(mA):
        for j in range(nA):
            _, Lodd, _, _ = blocks_of(A[i, j], q, S)
            G2 = (T @ Lodd @ Tinv) % q
            for s in range(4):
                for sp in range(4):
                    if G2[s, sp] % q == 0: continue
                    a, b = s//2, s % 2; ap, bp = sp//2, sp % 2
                    for be in range(nB):
                        H[rZ(j, a, b, be), c2(i, ap, bp, be)] = \
                            (H[rZ(j, a, b, be), c2(i, ap, bp, be)] + G2[s, sp]) % q
    return H, (rZ, c1, c2)

# ---------------- proposed H_Z^(5) ---------------------------------------
def proposed_HZ5(A, B, q, rhos):
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    def rZ(j, a, b, be):      return (((j*2)+a)*2+b)*nB + be
    def c1(j, a, b, mu):      return (((j*2)+a)*2+b)*mB + mu
    def c2(i, a, b, be):      return 4*nA*mB + (((i*2)+a)*2+b)*nB + be
    P = np.zeros((4*nA*nB, 4*nA*mB + 4*mA*nB), dtype=np.int64)
    # term1: I_{2nA} (x) Bbar : delta_jj' delta_aa' rho(B[mu,beta])_{b,b'}
    for j in range(nA):
        for be in range(nB):
            for mu in range(mB):
                rho_b = sum(int(B[mu, be][i]) * rhos[g] for i, g in enumerate(ELEMS)) % q
                for b in range(2):
                    for bp in range(2):
                        if rho_b[b, bp] % q == 0: continue
                        for a in range(2):
                            P[rZ(j, a, b, be), c1(j, a, bp, mu)] = \
                                (P[rZ(j, a, b, be), c1(j, a, bp, mu)] + rho_b[b, bp]) % q
    # term2: Atilde (x) I_{2nB} : rho(A[i,j])_{a,a'} delta_bb' delta_beta,beta'
    for i in range(mA):
        for j in range(nA):
            rho_a = sum(int(A[i, j][t]) * rhos[g] for t, g in enumerate(ELEMS)) % q
            for a in range(2):
                for ap in range(2):
                    if rho_a[a, ap] % q == 0: continue
                    for b in range(2):
                        for be in range(nB):
                            P[rZ(j, a, b, be), c2(i, ap, b, be)] = \
                                (P[rZ(j, a, b, be), c2(i, ap, b, be)] + rho_a[a, ap]) % q
    return P

# ---------------- twists --------------------------------------------------
def twist_matrices(slot, J, q, mA, nA, mB, nB):
    """Row and col conjugation matrices acting as J on 'a' or 'b' slot of H_Z."""
    def rZ(j, a, b, be):      return (((j*2)+a)*2+b)*nB + be
    def c1(j, a, b, mu):      return (((j*2)+a)*2+b)*mB + mu
    def c2(i, a, b, be):      return 4*nA*mB + (((i*2)+a)*2+b)*nB + be
    Rn, Cn = 4*nA*nB, 4*nA*mB + 4*mA*nB
    PR = np.zeros((Rn, Rn), dtype=np.int64)
    PC = np.zeros((Cn, Cn), dtype=np.int64)
    for j in range(nA):
        for x in range(2):
            for x2 in range(2):
                for b in range(2):
                    for be in range(nB):
                        if slot == 'a': PR[rZ(j, x, b, be), rZ(j, x2, b, be)] = J[x, x2]
                        else:           PR[rZ(j, b, x, be), rZ(j, b, x2, be)] = J[x, x2]
        for mu in range(mB):
            for x in range(2):
                for x2 in range(2):
                    for b in range(2):
                        if slot == 'a': PC[c1(j, x, b, mu), c1(j, x2, b, mu)] = J[x, x2]
                        else:           PC[c1(j, b, x, mu), c1(j, b, x2, mu)] = J[x, x2]
    for i in range(mA):
        for x in range(2):
            for x2 in range(2):
                for b in range(2):
                    for be in range(nB):
                        if slot == 'a': PC[c2(i, x, b, be), c2(i, x2, b, be)] = J[x, x2]
                        else:           PC[c2(i, b, x, be), c2(i, b, x2, be)] = J[x, x2]
    return PR, PC

# ---------------- driver --------------------------------------------------
def run(q):
    print(f"===== q = {q} =====")
    rhos = rho_mats(q); J = rhos[I]; Jinv = inv_mat(J, q)
    ok_id = analytic_identities(q)
    print(f"analytic identities [R(x)^T = R(x^iota); rho(x^iota)=J rho^T J^-1; "
          f"rho(x^iota)^T = -J rho J; J(-J rho J)J^-1 = rho]: {'OK' if ok_id else 'FAIL'}")
    S = build_basis(q, rhos); T = T_matrix(q, rhos)
    rng = np.random.default_rng(17)
    results = {"raw==prop": True, "Jw==prop": True, "Ja==prop(should be False)": True,
               "Jab==prop": True}
    for (mA, nA, mB, nB) in [(1,1,1,1), (2,2,2,2), (1,2,2,1)]:
        A = rng.integers(0, q, size=(mA, nA, 8), dtype=np.int64)
        B = rng.integers(0, q, size=(mB, nB, 8), dtype=np.int64)
        Hraw, _ = raw_HZ5(A, B, q, rhos, S, T)
        P = proposed_HZ5(A, B, q, rhos)
        Ja, Ca = twist_matrices('a', J, q, mA, nA, mB, nB)
        Jw, Cw = twist_matrices('b', J, q, mA, nA, mB, nB)
        H_a  = (Ja @ Hraw @ inv_mat(Ca, q)) % q          # H_X-style twist (u-slot)
        H_w  = (Jw @ Hraw @ inv_mat(Cw, q)) % q          # twist on w-slot
        H_ab = (Ja @ Jw @ Hraw @ inv_mat(Ca, q) @ inv_mat(Cw, q)) % q  # both slots
        e_raw = np.array_equal(Hraw, P)
        e_w   = np.array_equal(H_w, P)
        e_a   = np.array_equal(H_a, P)
        e_ab  = np.array_equal(H_ab, P)
        results["raw==prop"] &= e_raw
        results["Jw==prop"] &= e_w
        results["Ja==prop(should be False)"] &= (not e_a)
        results["Jab==prop"] &= e_ab
        # rank sanity: all variants have equal rank
        from m2_component_hx import inv_mat as _im
        def rk(M):
            Mc = M % q; r = 0
            rr, cc = Mc.shape
            for c in range(cc):
                piv = None
                for i in range(r, rr):
                    if Mc[i, c] % q: piv = i; break
                if piv is None: continue
                Mc[[r, piv]] = Mc[[piv, r]]
                Mc[r] = (Mc[r] * pow(int(Mc[r, c]), q-2, q)) % q
                for i in range(rr):
                    if i != r and Mc[i, c] % q:
                        Mc[i] = (Mc[i] - Mc[i, c]*Mc[r]) % q
                r += 1
            return r
        print(f"  A=({mA}x{nA}) B=({mB}x{nB}): raw==prop {e_raw} | J-on-w==prop {e_w} | "
              f"J-on-a==prop {e_a} (H_X twist) | both==prop {e_ab} | "
              f"ranks raw/Jw/prop = {rk(Hraw)}/{rk(H_w)}/{rk(P)}")
    print(f"  verdict: proposed holds EXACTLY after J on the w-slot: {results['Jw==prop']}; "
          f"raw never equals proposed: {not results['raw==prop']}; "
          f"H_X-style twist (J on u) does NOT yield proposed: {results['Ja==prop(should be False)']}; "
          f"both-slot twist fails: {not results['Jab==prop']}")

if __name__ == "__main__":
    for q in (5, 13):
        run(q)
        print()
