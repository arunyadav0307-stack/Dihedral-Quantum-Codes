#!/usr/bin/env python3
"""Dimension formula for LP over Q8 (odd q): direct rank vs component-wise.

Conventions (Def 2.10 of arXiv:2310.15092v3, verified against extracted text):
  A in Mat_{mA x nA}(Fq[G]), B in Mat_{mB x nB}(Fq[G]).
  L(a)_{h,g} = a_{h g^{-1}},   R(a)_{h,g} = a_{g^{-1} h}.
  H_X = [ (A^natural) (x) I_{mB},  -I_{mA} (x) B^natural ],  entries L(a_ij)^T, R(b_mn).
  H_Z = [ I_{nA} (x) (B^natural)^T,  (A^natural)^T (x) I_{nB} ].
  N = (nA*mB + mA*nB)|G|,  |G| = 8.
Row/col slots (physical qudits):
  H_X rows (i,g,mu); H_Z rows (j,g,beta).
  Col register 1 = (j in [nA], mB-slot, g) ; register 2 = (i in [mA], nB-slot, g).
Component formula (odd q, -1 = p^2+r^2 solvable in Fq):
  4 linear components chi_p (p = (+-1,+-1)) + 1 component M2(Fq) via rho.
  rank HX = sum_p rank[M_A^p (x) I_mB, -I_mA (x) M_B^p] + rank[A5 (x) I_{2mB}, -I_{2mA} (x) B5]
  rank HZ = sum_p rank[I_nA (x) (M_B^p)^T, (M_A^p)^T (x) I_nB]
            + rank[I_{2nA} (x) Bb5, Ac5 (x) I_{2nB}]      <-- no factor 2 (verified below)
"""
import numpy as np, random

# ---------------- Q8 arithmetic (coords w + x i + y j + z k) ----------------
def q8_mul(g, h):
    w1,x1,y1,z1 = g; w2,x2,y2,z2 = h
    return (w1*w2 - x1*x2 - y1*y2 - z1*z2,
            w1*x2 + x1*w2 + y1*z2 - z1*y2,
            w1*y2 - x1*z2 + y1*w2 + z1*x2,
            w1*z2 + x1*y2 - y1*x2 + z1*w2)
def q8_conj(g):
    w,x,y,z = g; return (w,-x,-y,-z)
ONE=(1,0,0,0); MINUS1=(-1,0,0,0); I=(0,1,0,0); J=(0,0,1,0); K=(0,0,0,1)
MI=q8_mul(I,MINUS1); MJ=q8_mul(J,MINUS1); MK=q8_mul(K,MINUS1)
ELEMS = [ONE, MINUS1, I, MI, J, MJ, K, MK]
IDX = {e:i for i,e in enumerate(ELEMS)}
assert len(IDX)==8
def inv(g): return q8_conj(g)   # Q8: g^{-1} = conjugate

def mat_L(a, q):   # L(a)_{h,g} = a_{h g^{-1}}
    M = np.zeros((8,8), dtype=np.int64)
    for gi,g in enumerate(ELEMS):
        for hi,h in enumerate(ELEMS):
            M[hi,gi] = a[IDX[q8_mul(h, inv(g))]] % q
    return M

def mat_R(a, q):   # R(a)_{h,g} = a_{g^{-1} h}
    M = np.zeros((8,8), dtype=np.int64)
    for gi,g in enumerate(ELEMS):
        for hi,h in enumerate(ELEMS):
            M[hi,gi] = a[IDX[q8_mul(inv(g), h)]] % q
    return M

# ---------------- irreps over Fq ----------------
def chi_table(eps, delta):
    return {ONE:1, MINUS1:1, I:eps, MI:eps, J:delta, MJ:delta,
            K:eps*delta, MK:eps*delta}

def find_pr(q):   # p^2 + r^2 = -1 in Fq
    for p in range(q):
        for r in range(q):
            if (p*p + r*r) % q == (q-1) % q:
                return p, r
    raise ValueError("no p,r for q=%d" % q)

def rho_mats(q):
    p, r = find_pr(q)
    ri = np.array([[0,1],[-1,0]], dtype=np.int64) % q
    rj = np.array([[p,r],[r,-p]], dtype=np.int64) % q
    rk = (ri @ rj) % q
    mats = {ONE: np.eye(2,dtype=np.int64)%q, MINUS1: (-np.eye(2,dtype=np.int64))%q,
            I: ri, MI: (-ri)%q, J: rj, MJ: (-rj)%q, K: rk, MK: (-rk)%q}
    # verify group relations mod q
    assert np.array_equal(mats[I]@mats[I]%q, mats[MINUS1])
    assert np.array_equal(mats[J]@mats[J]%q, mats[MINUS1])
    assert np.array_equal(mats[K]@mats[K]%q, mats[MINUS1])
    assert np.array_equal(mats[I]@mats[J]%q, mats[K])
    assert np.array_equal(mats[J]@mats[I]%q, mats[MK])   # j*i = -k
    return mats

def chi_img(a, eps, delta, q):
    tab = chi_table(eps, delta)
    return sum(int(a[i])*tab[g] for i,g in enumerate(ELEMS)) % q

def rho_img(a, mats, q):
    M = np.zeros((2,2), dtype=np.int64)
    for i,g in enumerate(ELEMS):
        M = (M + int(a[i])*mats[g]) % q
    return M

# ---------------- exact modular rank ----------------
def rank_modq(M, q):
    M = np.array(M, dtype=np.int64) % q
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i,c] % q != 0: piv = i; break
        if piv is None: continue
        M[[r,piv]] = M[[piv,r]]
        invp = pow(int(M[r,c]), q-2, q)
        M[r] = (M[r]*invp) % q
        for i in range(rows):
            if i != r and M[i,c] % q != 0:
                M[i] = (M[i] - M[i,c]*M[r]) % q
        r += 1
        if r == rows: break
    return r

def kron(A, B, q): return np.kron(A, B) % q

# ---------------- direct H_X, H_Z (Def 2.10, 8-dim group space) ------------
def build_direct(A, B, q):
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    def rX(i,g,mu):   return ((i*8)+g)*mB + mu
    def rZ(j,g,be):   return ((j*8)+g)*nB + be
    def c1(j,mu,g):   return ((j*mB)+mu)*8 + g                    # register 1 (nA, mB, G)
    def c2(i,nu,g):   return (nA*mB)*8 + ((i*nB)+nu)*8 + g        # register 2 (mA, nB, G), offset
    rXs, cXs = mA*8*mB, (nA*mB + mB*0 + mB*0)*0 + (nA*mB)*8 + (mA*nB)*8
    rZs = nA*8*nB
    HX = np.zeros((rXs, cXs), dtype=np.int64)
    HZ = np.zeros((rZs, cXs), dtype=np.int64)
    # H_X term1: entry L(a_ij)^T[g,g'] * delta_{mu,mu'}
    for i in range(mA):
        for j in range(nA):
            LT = mat_L(A[i,j], q).T % q
            for g in range(8):
                for gp in range(8):
                    if LT[g,gp] % q == 0: continue
                    for mu in range(mB):
                        HX[rX(i,g,mu), c1(j,mu,gp)] = (HX[rX(i,g,mu), c1(j,mu,gp)] + LT[g,gp]) % q
    # H_X term2: entry -delta_{ii'} R(b_{mu nu})[g,g']
    for i in range(mA):
        for mu in range(mB):
            for nu in range(nB):
                Rm = mat_R(B[mu,nu], q)
                for g in range(8):
                    for gp in range(8):
                        if Rm[g,gp] % q == 0: continue
                        HX[rX(i,g,mu), c2(i,nu,gp)] = (HX[rX(i,g,mu), c2(i,nu,gp)] - Rm[g,gp]) % q
    # H_Z term1: entry delta_{jj'} R(b_{beta' beta})[g',g]
    for j in range(nA):
        for be in range(nB):            # row slot beta in [nB]
            for bep in range(mB):       # col slot beta' in [mB]
                Rm = mat_R(B[bep,be], q)
                for g in range(8):
                    for gp in range(8):
                        if Rm[gp,g] % q == 0: continue
                        HZ[rZ(j,g,be), c1(j,bep,gp)] = (HZ[rZ(j,g,be), c1(j,bep,gp)] + Rm[gp,g]) % q
    # H_Z term2: entry L(a_{ij})[g,g'] delta_{beta,beta'}   (i = col slot in [mA], j = row slot in [nA])
    for i in range(mA):
        for j in range(nA):
            Lm = mat_L(A[i,j], q)
            for g in range(8):
                for gp in range(8):
                    if Lm[g,gp] % q == 0: continue
                    for be in range(nB):
                        HZ[rZ(j,g,be), c2(i,be,gp)] = (HZ[rZ(j,g,be), c2(i,be,gp)] + Lm[g,gp]) % q
    return HX, HZ

# ---------------- component-wise formula ----------------------------------
def component_formula(A, B, q, mats, diag=None):
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    rX = rZ = 0
    # --- 4 linear components ---
    for eps in (1,-1):
        for delta in (1,-1):
            MA = np.array([[chi_img(A[i,j],eps,delta,q) for j in range(nA)] for i in range(mA)], dtype=np.int64)
            MB = np.array([[chi_img(B[i,j],eps,delta,q) for j in range(nB)] for i in range(mB)], dtype=np.int64)
            HXp = np.hstack([kron(MA, np.eye(mB,dtype=np.int64), q),
                             (-kron(np.eye(mA,dtype=np.int64), MB, q)) % q])
            HZp = np.hstack([kron(np.eye(nA,dtype=np.int64), MB.T % q, q),
                             kron(MA.T % q, np.eye(nB,dtype=np.int64), q)])
            rX += rank_modq(HXp, q); rZ += rank_modq(HZp, q)
    # --- component M2(Fq): build entry-wise in physical slots ---
    # H_X^(5): rows (i,u,w,mu); term1 cols (j,u',w',mu'); term2 cols (i',u',w',nu)
    def rX5(i,u,w,mu): return (((i*2)+u)*2+w)*mB + mu
    def cX1(j,up,wp,mu): return (((j*2)+up)*2+wp)*mB + mu
    def cX2(i,up,wp,nu): return 4*nA*mB + (((i*2)+up)*2+wp)*nB + nu
    HX5 = np.zeros((4*mA*mB, 4*nA*mB + 4*mA*nB), dtype=np.int64)
    for i in range(mA):
        for j in range(nA):
            raT = rho_img(A[i,j], mats, q).T % q
            for u in range(2):
                for up in range(2):
                    if raT[u,up] % q == 0: continue
                    for w in range(2):
                        for mu in range(mB):
                            HX5[rX5(i,u,w,mu), cX1(j,up,w,mu)] = (HX5[rX5(i,u,w,mu), cX1(j,up,w,mu)] + raT[u,up]) % q
    for i in range(mA):
        for mu in range(mB):
            for nu in range(nB):
                rbT = rho_img(B[mu,nu], mats, q).T % q
                for w in range(2):
                    for wp in range(2):
                        if rbT[w,wp] % q == 0: continue
                        for u in range(2):
                            HX5[rX5(i,u,w,mu), cX2(i,u,wp,nu)] = (HX5[rX5(i,u,w,mu), cX2(i,u,wp,nu)] - rbT[w,wp]) % q
    # H_Z^(5): rows (j,u,w,beta); term1 cols (j',u',w',beta' in [mB]); term2 cols (i in [mA],u',w',beta')
    def rZ5(j,u,w,be): return (((j*2)+u)*2+w)*nB + be
    def cZ1(j,up,wp,bep): return (((j*2)+up)*2+wp)*mB + bep
    def cZ2(i,up,wp,be): return 4*nA*mB + (((i*2)+up)*2+wp)*nB + be
    HZ5 = np.zeros((4*nA*nB, 4*nA*mB + 4*mA*nB), dtype=np.int64)
    for j in range(nA):
        for be in range(nB):
            for bep in range(mB):
                rb = rho_img(B[bep,be], mats, q)
                for w in range(2):
                    for wp in range(2):
                        if rb[w,wp] % q == 0: continue
                        for u in range(2):
                            HZ5[rZ5(j,u,w,be), cZ1(j,u,wp,bep)] = (HZ5[rZ5(j,u,w,be), cZ1(j,u,wp,bep)] + rb[w,wp]) % q
    for i in range(mA):
        for j in range(nA):
            ra = rho_img(A[i,j], mats, q)
            for u in range(2):
                for up in range(2):
                    if ra[u,up] % q == 0: continue
                    for w in range(2):
                        for be in range(nB):
                            HZ5[rZ5(j,u,w,be), cZ2(i,up,w,be)] = (HZ5[rZ5(j,u,w,be), cZ2(i,up,w,be)] + ra[u,up]) % q
    rX5rk, rZ5rk = rank_modq(HX5, q), rank_modq(HZ5, q)
    rX += rX5rk; rZ += rZ5rk
    if diag is not None:
        # diagnostic: is rank(HZ5) = 2 * rank of the half-size matrix [I_nA (x) Bb, Ac (x) I_nB]?
        # half-size matrix built entry-wise on slots (j,w,beta) and (j,u,beta):
        H = np.zeros((2*nA*nB, 2*nA*mB + 2*mA*nB), dtype=np.int64)
        def rh(j,w,be): return (j*2+w)*nB + be
        def ch1(j,wp,bep): return (j*2+wp)*mB + bep
        def ch2(i,wp,be): return 2*nA*mB + (i*2+wp)*nB + be
        for j in range(nA):
            for be in range(nB):
                for bep in range(mB):
                    rb = rho_img(B[bep,be], mats, q)
                    for w in range(2):
                        for wp in range(2):
                            H[rh(j,w,be), ch1(j,wp,bep)] = (H[rh(j,w,be), ch1(j,wp,bep)] + rb[w,wp]) % q
        # proper half-size matrix: term1 rows (j,w,beta), term2 rows (j,u,beta)
        H = np.zeros((2*nA*nB, 2*nA*mB + 2*mA*nB), dtype=np.int64)
        for j in range(nA):
            for be in range(nB):
                for bep in range(mB):
                    rb = rho_img(B[bep,be], mats, q)
                    for w in range(2):
                        for wp in range(2):
                            H[rh(j,w,be), ch1(j,wp,bep)] = (H[rh(j,w,be), ch1(j,wp,bep)] + rb[w,wp]) % q
        for i in range(mA):
            for j in range(nA):
                ra = rho_img(A[i,j], mats, q)
                for u in range(2):
                    for up in range(2):
                        if ra[u,up] % q == 0: continue
                        for be in range(nB):
                            H[rh(j,u,be), ch2(i,up,be)] = (H[rh(j,u,be), ch2(i,up,be)] + ra[u,up]) % q
        diag['rZ5'] = rZ5rk
        diag['rZ5_half_x2'] = 2*rank_modq(H, q)
    return rX, rZ

# ---------------- algebra relation checks (Wedderburn, sub-tasks 1-2) ------
def check_algebra(q, mats):
    ok = True
    # (a) chi multiplicative: chi(g)chi(h) = chi(gh) for all g,h
    for eps in (1,-1):
        for delta in (1,-1):
            tab = chi_table(eps, delta)
            for g in ELEMS:
                for h in ELEMS:
                    if (tab[g]*tab[h]) % q != tab[q8_mul(g,h)] % q:
                        ok = False
    # (b) rho homomorphism: rho(g)rho(h) = rho(gh) for all g,h
    for g in ELEMS:
        for h in ELEMS:
            if not np.array_equal((mats[g]@mats[h]) % q, mats[q8_mul(g,h)] % q):
                ok = False
    # (c) idempotents e_chi = (1/8) sum chi(g) g  and e_rho = (1-z)/2 in Fq[Q8]
    z_vec = np.zeros(8, dtype=np.int64); z_vec[IDX[MINUS1]] = 1
    one_vec = np.zeros(8, dtype=np.int64); one_vec[IDX[ONE]] = 1
    def conv(u, v):   # convolution in Fq[Q8]
        out = np.zeros(8, dtype=np.int64)
        for i,g in enumerate(ELEMS):
            if u[i] % q == 0: continue
            for j,h in enumerate(ELEMS):
                if v[j] % q == 0: continue
                out[IDX[q8_mul(g,h)]] = (out[IDX[q8_mul(g,h)]] + int(u[i])*int(v[j])) % q
        return out
    inv8 = pow(8 % q, q-2, q)
    es = []
    for eps in (1,-1):
        for delta in (1,-1):
            tab = chi_table(eps, delta)
            e = np.array([inv8*tab[g] % q for g in ELEMS], dtype=np.int64)
            if not np.array_equal(conv(e,e) % q, e % q): ok = False   # idempotent
            for f in es:
                if not np.array_equal(conv(e,f) % q, np.zeros(8,dtype=np.int64)): ok = False  # orthogonal
            es.append(e)
    e_rho = (one_vec - z_vec) * pow(2 % q, q-2, q) % q
    if not np.array_equal(conv(e_rho,e_rho) % q, e_rho): ok = False
    for e in es:
        if not np.array_equal(conv(e,e_rho) % q, np.zeros(8,dtype=np.int64)): ok = False
    ssum = e_rho.copy()
    for e in es: ssum = (ssum + e) % q
    if not np.array_equal(ssum % q, one_vec): ok = False             # sum of primitive idempotents = 1
    # (d) rho-image spans M2(Fq): {I, rho(i), rho(j), rho(k)} linearly independent
    mats4 = np.stack([np.eye(2,dtype=np.int64)%q, mats[I], mats[J], mats[K]]).reshape(4,4)
    if rank_modq(mats4, q) != 4: ok = False
    return ok

# ---------------- test driver ---------------------------------------------
def run_case(A, B, q, mats, label):
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    N = (nA*mB + mA*nB)*8
    HX, HZ = build_direct(A, B, q)
    assert HX.shape == (mA*8*mB, N) and HZ.shape == (nA*8*nB, N), (HX.shape, HZ.shape, N)
    orth = bool(np.all((HX @ HZ.T) % q == 0))
    rX_d, rZ_d = rank_modq(HX, q), rank_modq(HZ, q)
    diag = {}
    rX_c, rZ_c = component_formula(A, B, q, mats, diag=diag)
    ok = (rX_d == rX_c) and (rZ_d == rZ_c) and orth
    extra = ""
    if diag:
        extra = f" | Z5 full={diag['rZ5']} vs 2*half={diag['rZ5_half_x2']}"
    print(f"{label:30s} q={q:2d} N={N:3d} | direct rX={rX_d:3d} rZ={rZ_d:3d} | "
          f"formula rX={rX_c:3d} rZ={rZ_c:3d} | orth={orth} | {'MATCH' if ok else '*** MISMATCH ***'}{extra}")
    return ok

if __name__ == "__main__":
    random.seed(7); np.random.seed(7)
    all_ok = True
    for q in (5, 11, 13, 17, 19):
        mats = rho_mats(q)
        alg_ok = check_algebra(q, mats)
        all_ok &= alg_ok
        print(f"algebra relations (chars, rho hom, idempotents e_chi/e_rho, spanning M2): q={q:2d} -> {'OK' if alg_ok else 'FAIL'}")
        def vec(m):
            v = np.zeros(8, dtype=np.int64)
            for e,c in m.items(): v[IDX[e]] = c % q
            return v
        ones = vec({ONE:1})
        a_z  = vec({ONE:1, MINUS1:1})          # 1 + z
        a_i  = vec({I:1})
        # hand examples (1x1): expected K values: 0, 8, 0
        all_ok &= run_case(np.array([[ones]]), np.array([[ones]]), q, mats, "ex1 a=b=1 (K=0)")
        all_ok &= run_case(np.array([[a_z]]),  np.array([[a_z]]),  q, mats, "ex2 a=b=1+z (K=8)")
        all_ok &= run_case(np.array([[a_i]]),  np.array([[ones]]), q, mats, "ex3 a=i,b=1 (K=0)")
        # random 1x1
        for t in range(6):
            a = np.random.randint(0, q, size=8, dtype=np.int64)
            b = np.random.randint(0, q, size=8, dtype=np.int64)
            all_ok &= run_case(np.array([[a]]), np.array([[b]]), q, mats, f"rand1x1 #{t}")
        # random 2x2
        for t in range(6):
            A = np.random.randint(0, q, size=(2,2,8), dtype=np.int64)
            B = np.random.randint(0, q, size=(2,2,8), dtype=np.int64)
            all_ok &= run_case(A, B, q, mats, f"rand2x2 #{t}")
        # mixed shapes A 1x2, B 2x1
        for t in range(3):
            A = np.random.randint(0, q, size=(1,2,8), dtype=np.int64)
            B = np.random.randint(0, q, size=(2,1,8), dtype=np.int64)
            all_ok &= run_case(A, B, q, mats, f"mixed 1x2 / 2x1 #{t}")
        # random 3x3
        for t in range(3):
            A = np.random.randint(0, q, size=(3,3,8), dtype=np.int64)
            B = np.random.randint(0, q, size=(3,3,8), dtype=np.int64)
            all_ok &= run_case(A, B, q, mats, f"rand3x3 #{t}")
        # reversed mixed shapes A 2x1, B 1x2
        for t in range(2):
            A = np.random.randint(0, q, size=(2,1,8), dtype=np.int64)
            B = np.random.randint(0, q, size=(1,2,8), dtype=np.int64)
            all_ok &= run_case(A, B, q, mats, f"mixed 2x1 / 1x2 #{t}")
        # sparse: entries in {0,1}
        for t in range(3):
            A = np.random.randint(0, 2, size=(2,2,8), dtype=np.int64)
            B = np.random.randint(0, 2, size=(2,2,8), dtype=np.int64)
            all_ok &= run_case(A, B, q, mats, f"binary-sparse 2x2 #{t}")
    print("\nALL CHECKS PASSED" if all_ok else "\nFAILURES PRESENT")
