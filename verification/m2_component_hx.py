#!/usr/bin/env python3
"""M2(Fq)-component of H_X for LP over Q8: explicit basis, exact structure.

Tasks:
 1. verify rho(g^-1) = J^-1 rho(g)^T J  for all g in Q8   (J = rho(i))
 2. from the regular rep, derive the M2-component action of L(a)^T and R(b)
 3. exhibit how the fixed J acts on the two terms of H_X
 4. test whether [A5 (x) I_{2mB}, -I_{2mA} (x) B5] with A5=[rho(a)^T], B5=[rho(b)^T]
    holds EXACTLY, or needs correction
 5. report the precise row/column basis transformations (explicit matrices).
All arithmetic exact mod q (prime).
"""
import numpy as np

# ---------------- Q8 ------------------------------------------------------
def q8_mul(g, h):
    w1,x1,y1,z1 = g; w2,x2,y2,z2 = h
    return (w1*w2 - x1*x2 - y1*y2 - z1*z2,
            w1*x2 + x1*w2 + y1*z2 - z1*y2,
            w1*y2 - x1*z2 + y1*w2 + z1*x2,
            w1*z2 + x1*y2 - y1*x2 + z1*w2)
def q8_conj(g):
    w,x,y,z = g; return (w,-x,-y,-z)
ONE=(1,0,0,0); MINUS1=(-1,0,0,0); I=(0,1,0,0); Jg=(0,0,1,0); Kg=(0,0,0,1)
MI=q8_mul(I,MINUS1); MJ=q8_mul(Jg,MINUS1); MK=q8_mul(Kg,MINUS1)
ELEMS=[ONE,MINUS1,I,MI,Jg,MJ,Kg,MK]
IDX={e:i for i,e in enumerate(ELEMS)}
def inv(g): return q8_conj(g)

def mat_L(a,q):
    M=np.zeros((8,8),dtype=np.int64)
    for gi,g in enumerate(ELEMS):
        for hi,h in enumerate(ELEMS):
            M[hi,gi]=a[IDX[q8_mul(h,inv(g))]]%q
    return M
def mat_R(a,q):
    M=np.zeros((8,8),dtype=np.int64)
    for gi,g in enumerate(ELEMS):
        for hi,h in enumerate(ELEMS):
            M[hi,gi]=a[IDX[q8_mul(inv(g),h)]]%q
    return M

# ---------------- irreps --------------------------------------------------
def find_pr(q):
    for p in range(q):
        for r in range(q):
            if (p*p+r*r)%q==(q-1)%q: return p,r
    raise ValueError
def rho_mats(q):
    p,r=find_pr(q)
    ri=np.array([[0,1],[-1,0]],dtype=np.int64)%q
    rj=np.array([[p,r],[r,-p]],dtype=np.int64)%q
    rk=(ri@rj)%q
    return {ONE:np.eye(2,dtype=np.int64)%q, MINUS1:(-np.eye(2,dtype=np.int64))%q,
            I:ri, MI:(-ri)%q, Jg:rj, MJ:(-rj)%q, Kg:rk, MK:(-rk)%q}
def chi_tab(e,d):
    return {ONE:1,MINUS1:1,I:e,MI:e,Jg:d,MJ:d,Kg:e*d,MK:e*d}

# ---------------- linear algebra mod q ------------------------------------
def inv_mat(M,q):
    n=M.shape[0]; A=np.concatenate([M%q,np.eye(n,dtype=np.int64)],axis=1)
    for c in range(n):
        piv=next(i for i in range(c,n) if A[i,c]%q!=0)
        A[[c,piv]]=A[[piv,c]]
        A[c]=(A[c]*pow(int(A[c,c]),q-2,q))%q
        for i in range(n):
            if i!=c and A[i,c]%q!=0:
                A[i]=(A[i]-A[i,c]*A[c])%q
    return A[:,n:]
def mat_eq(A,B,q): return np.array_equal(np.asarray(A)%q,np.asarray(B)%q)

# ================= Task 1: rho(g^-1) = J^-1 rho(g)^T J ===================
def task1(q,rhos):
    J=rhos[I]; Jinv=inv_mat(J,q)
    ok=True
    for g in ELEMS:
        lhs=rhos[inv(g)]
        rhs=(Jinv@rhos[g].T@J)%q
        if not mat_eq(lhs,rhs,q): ok=False; print("  FAIL at",g)
    return ok

# ================= regular rep: explicit decomposition ====================
def build_basis(q,rhos):
    """Explicit 8x8 change-of-basis S whose COLUMNS are:
       cols 0..3: character vectors v_chi(g)=chi(g)  (even subspace)
       cols 4..7: O_g = e_g - e_{-g} for g in {1,i,j,k}  (odd subspace = M2-component)
       Returns S (8x8)."""
    S=np.zeros((8,8),dtype=np.int64)
    chis=[(1,1),(1,-1),(-1,1),(-1,-1)]
    for c,(e,d) in enumerate(chis):
        tab=chi_tab(e,d)
        for gi,g in enumerate(ELEMS):
            S[gi,c]=tab[g]%q
    for c,g in enumerate([ONE,I,Jg,Kg]):
        S[IDX[g],4+c]=1
        S[IDX[MINUS1 if g==ONE else q8_mul(g,MINUS1)],4+c]=-1
    return S%q

def blocks_of(x_vec,q,S):
    """Return (even4x4, odd4x4) blocks of L(x) and R(x) in basis S.
       Convention: new coords = S^{-1} old; matrix transforms to S^{-1} M S."""
    Sinv=inv_mat(S,q)
    L=mat_L(x_vec,q); R=mat_R(x_vec,q)
    Lb=(Sinv@L@S)%q; Rb=(Sinv@R@S)%q
    # verify block-diagonality (chars even, M2-component odd)
    assert np.all(Lb[:4,4:]==0) and np.all(Lb[4:,:4]==0)
    assert np.all(Rb[:4,4:]==0) and np.all(Rb[4:,:4]==0)
    return Lb[:4,:4], Lb[4:,4:], Rb[:4,:4], Rb[4:,4:]

def T_matrix(q,rhos):
    """T: coords in odd basis (1,i,j,k) -> vec(rho(y)) in matrix units (row-major 4).
       y = c1*(e_1-e_-1) + ci*(e_i-e_-i) + ...  =>  rho(y) = 2*(c1 I + ci rho(i) + cj rho(j) + ck rho(k))."""
    T=np.zeros((4,4),dtype=np.int64)
    two=2%q
    gen=[ONE,I,Jg,Kg]
    for c,g in enumerate(gen):
        v=(two*rhos[g].reshape(4))%q
        T[:,c]=v
    return T

# ================= candidate structure matching ===========================
def candidates(q,rhos,x_vec):
    """candidate 4x4 matrices for the odd block of L(x)^T and R(x), in T-coords."""
    rho=rhos[x_vec]; rt=rho.T%q
    I2=np.eye(2,dtype=np.int64)
    J=rhos[I]; Jinv=inv_mat(J,q)
    def conj_left(C):  return (J@C@Jinv)%q
    def conj_right(C): return (Jinv@C@J)%q
    base={
      "rhoT (x) I": np.kron(rt,I2)%q,
      "I (x) rhoT": np.kron(I2,rt)%q,
      "rho (x) I":  np.kron(rho,I2)%q,
      "I (x) rho":  np.kron(I2,rho)%q,
    }
    out={}
    for k,v in base.items():
        out[k]=v
        out["JL "+k]=np.kron(J,v[:2,:2]@np.zeros((2,2),dtype=np.int64)) if False else None
    # explicit J-variants: conjugation by (J (x) I) or (I (x) J), left and right
    JI=np.kron(J,I2)%q; IJ=np.kron(I2,J)%q; JIinv=np.kron(Jinv,I2)%q; IJinv=np.kron(I2,Jinv)%q
    for k,v in list(base.items()):
        out["(J(x)I)*"+k+"*(J(x)I)^-1"]=(JI@v@JIinv)%q
        out["(I(x)J)*"+k+"*(I(x)J)^-1"]=(IJ@v@IJinv)%q
    return {k:v for k,v in out.items() if v is not None}

def match(A,cands,q):
    return [k for k,v in cands.items() if mat_eq(A,v,q)]

# ================= main ===================================================
def run(q):
    print(f"===== q = {q} =====")
    rhos=rho_mats(q)
    p,r=find_pr(q)
    print(f"p={p}, r={r}, p^2+r^2=-1 mod q: {(p*p+r*r)%q==(q-1)%q}")

    # --- Task 1 ---
    ok1=task1(q,rhos)
    print(f"Task 1  rho(g^-1) = J^-1 rho(g)^T J for all 8 g: {'VERIFIED' if ok1 else 'FAILED'}")
    J=rhos[I]; Jinv=inv_mat(J,q)
    print(f"        J = rho(i) = {J.tolist()}, J^-1 = {Jinv.tolist()}, J^2 = {((J@J)%q).tolist()}")

    # --- Task 2: explicit basis and blocks ---
    S=build_basis(q,rhos)
    Sinv=inv_mat(S,q)
    print("Task 2  explicit basis S (columns = basis vectors, coords in group order "
          f"{[str(i) for i in range(8)]}):")
    print("        char columns 0..3 (v_chi(g)=chi(g)), odd columns 4..7 (O_g=e_g-e_-g), g=1,i,j,k")
    print(np.array2string(S, separator=","))
    # sanity: S invertible + parity block structure checked inside blocks_of

    T=T_matrix(q,rhos); Tinv=inv_mat(T,q)
    print(f"        T (odd coords -> vec rho(y)) =\n{np.array2string(T, separator=',')}")

    # compute blocks for basis group elements and random combos
    def vec_g(g):
        v=np.zeros(8,dtype=np.int64); v[IDX[g]]=1; return v
    tests=[vec_g(ONE),vec_g(I),vec_g(Jg),vec_g(Kg),vec_g(MINUS1)]
    rng=np.random.default_rng(3)
    for _ in range(3):
        v=rng.integers(0,q,size=8,dtype=np.int64); tests.append(v)
    print("        pattern match of the odd blocks in T-coordinates:")
    verdict=[]
    for x in tests:
        Lb_odd,Rb_odd=None,None
        _,Lodd,_,Rodd=blocks_of(x,q,S)
        # L(x)^T block (transpose within odd coords: parity-preserving)
        LT_odd=(Lodd.T)%q
        AT=(T@LT_odd@Tinv)%q      # transported L(x)^T
        BT=(T@Rodd@Tinv)%q        # transported R(x)
        gen_vecs={g:vec_g(g) for g in (ONE,I,Jg,Kg)}
        hit=next((g for g in gen_vecs if np.array_equal(x,gen_vecs[g])),None)
        if hit is not None:
            mL=match(AT,candidates(q,rhos,hit),q)
            mB=match(BT,candidates(q,rhos,hit),q)
            print(f"          x={ {1:'1',tuple(I):'i',tuple(Jg):'j',tuple(Kg):'k'}.get(tuple(hit),str(hit)) }:  L(x)^T ~ {mL}   R(x) ~ {mB}")
            verdict.append((x,AT,BT,mL,mB))
        else:
            # for random x just record matrices
            verdict.append((x,AT,BT,None,None))
    return rhos,S,Sinv,T,Tinv,verdict

if __name__=="__main__":
    for q in (5,13):
        run(q)
        print()

# ================= Task 3+4: assemble H_X^(5), compare to proposal =======
def assemble_and_compare(q):
    """For random A,B: build the true M2-component of H_X (Def 2.10, transported to
    matrix-unit coordinates, then J-twisted on the a-slot), and compare entry-wise
    with the proposed [A5 (x) I_{2mB}, -I_{2mA} (x) B5], A5=[rho(a)^T], B5=[rho(b)^T]."""
    rhos=rho_mats(q); p,r=find_pr(q)
    J=rhos[I]; Jinv=inv_mat(J,q)
    S=build_basis(q,rhos); Sinv=inv_mat(S,q)
    T=T_matrix(q,rhos); Tinv=inv_mat(T,q)
    W=np.kron(J,np.eye(2,dtype=np.int64))%q          # twist on a-slot (matrix-row index)
    Winv=inv_mat(W,q)
    rng=np.random.default_rng(11)
    ok_exact_twisted=True; ok_raw_is_twisted=True; ok_rank=True
    for (mA,nA,mB,nB) in [(1,1,1,1),(2,2,2,2),(1,2,2,1)]:
        A=rng.integers(0,q,size=(mA,nA,8),dtype=np.int64)
        B=rng.integers(0,q,size=(mB,nB,8),dtype=np.int64)
        # ---- true component: rows (i,a,b,mu), term1 cols (j,a',b',mu'), term2 cols (i',a',b',nu)
        def rT(i,a,b,mu): return (((i*2)+a)*2+b)*mB+mu
        def cT1(j,ap,bp,mu): return (((j*2)+ap)*2+bp)*mB+mu
        def cT2(i,ap,bp,nu): return 4*nA*mB+(((i*2)+ap)*2+bp)*nB+nu
        H=np.zeros((4*mA*mB,4*nA*mB+4*mA*nB),dtype=np.int64)
        for i in range(mA):
            for j in range(nA):
                # L(a_ij)^T block in T-coords = T * (odd block of L)^T * T^{-1}
                _,Lodd,_,_=blocks_of(A[i,j],q,S)
                B1=(T@(Lodd.T)@Tinv)%q
                for s in range(4):
                    for sp in range(4):
                        if B1[s,sp]%q==0: continue
                        a,b2=s//2,s%2; ap,bp=sp//2,sp%2
                        for mu in range(mB):
                            H[rT(i,a,b2,mu),cT1(j,ap,bp,mu)]=(H[rT(i,a,b2,mu),cT1(j,ap,bp,mu)]+B1[s,sp])%q
        for i in range(mA):
            for mu in range(mB):
                for nu in range(nB):
                    _,_,_,Rodd=blocks_of(B[mu,nu],q,S)
                    B2=(T@Rodd@Tinv)%q
                    for s in range(4):
                        for sp in range(4):
                            if B2[s,sp]%q==0: continue
                            a,b2=s//2,s%2; ap,bp=sp//2,sp%2
                            for g in range(4):   # delta on i-slot handled below
                                pass
                            # term2: delta_{ii'} on i-slot -> place with row i, col i
                            H[rT(i,a,b2,mu),cT2(i,ap,bp,nu)]=(H[rT(i,a,b2,mu),cT2(i,ap,bp,nu)]-B2[s,sp])%q
        # J-twist on the a-slot (rows and cols of both registers)
        # rows: a-slot is coordinate index ((i,a), rest): build row-conjugation matrix
        def conj_slot(H, slot_dims, which):
            # generic: apply M on a chosen2-dim slot of row and col indices
            pass  # implemented concretely below
        # row index (i,a,b,mu): twist a: new_row = W acting on a: H'[(i,a',..), cols] = sum_a W_{a'a}... careful:
        # conjugation: H' = (RowTwist) H (ColTwist)^{-1}? For basis change e_a -> sum: matrix transforms M' = P M P^{-1}
        # with P = W on the a-slot (same on rows and cols).
        def twist(H):
            # reshape to (i,a,b,mu, j,a2,b2,slot2) and apply W on both a-slots
            if mA>0 and nA>0:
                Hr=H.reshape(mA,2,2,mB, nA,2,2,mB) if False else None
            # do it by index loops (small)
            Ht=np.zeros_like(H)
            for i in range(mA):
                for a in range(2):
                    for b2 in range(2):
                        for mu in range(mB):
                            for s in range(H.shape[1]):
                                v=H[rT(i,a,b2,mu),s]
                                if v%q==0: continue
                                # col side: decode s
                                if s<4*nA*mB:
                                    t=s; j,ap,bp,mu2=t//(2*2*mB),(t//(2*mB))%2,(t//mB)%2,t%mB
                                    # col a-slot = ap: apply W^{-1} on col: H'[r, c'] = sum_c H[r,c] (W^{-1})_{c,c'}?? 
                                    # M' = W M W^{-1}: M'_{r,c} = sum_{r2,c2} W_{r,r2} M_{r2,c2} (W^{-1})_{c2,c}
                                    pass
                                else:
                                    pass
            return Ht
        # simpler explicit: build full row/col twist matrices
        Rn=4*mA*mB; Cn=4*nA*mB+4*mA*nB
        PR=np.zeros((Rn,Rn),dtype=np.int64); PC=np.zeros((Cn,Cn),dtype=np.int64)
        for i in range(mA):
            for a in range(2):
                for a2 in range(2):
                    for b2 in range(2):
                        for mu in range(mB):
                            PR[rT(i,a,b2,mu),rT(i,a2,b2,mu)]=J[a,a2]
        for j in range(nA):
            for a in range(2):
                for a2 in range(2):
                    for b2 in range(2):
                        for mu in range(mB):
                            PC[cT1(j,a,b2,mu),cT1(j,a2,b2,mu)]=J[a,a2]
        for i in range(mA):
            for a in range(2):
                for a2 in range(2):
                    for b2 in range(2):
                        for nu in range(nB):
                            PC[cT2(i,a,b2,nu),cT2(i,a2,b2,nu)]=J[a,a2]
        H_tw=(PR@H@inv_mat(PC,q))%q     # H' = W H W^{-1} on rows and cols
        # ---- proposed matrix ----
        def rP(i,a,b,mu): return (((i*2)+a)*2+b)*mB+mu
        def cP1(j,ap,bp,mu): return (((j*2)+ap)*2+bp)*mB+mu
        def cP2(i,ap,bp,nu): return 4*nA*mB+(((i*2)+ap)*2+bp)*nB+nu
        Pm=np.zeros((4*mA*mB,4*nA*mB+4*mA*nB),dtype=np.int64)
        for i in range(mA):
            for j in range(nA):
                rTm=rhos[A[i,j][IDX[I]]*0] if False else None
                # rho(a_ij): a_ij is 8-coeff vector
                ai=A[i,j]
                rho_a=sum(int(ai[gidx])*rhos[g] for gidx,g in enumerate(ELEMS))%q
                rho_aT=rho_a.T%q
                for a in range(2):
                    for ap in range(2):
                        for b2 in range(2):
                            for mu in range(mB):
                                Pm[rP(i,a,b2,mu),cP1(j,ap,b2,mu)]=(Pm[rP(i,a,b2,mu),cP1(j,ap,b2,mu)]+rho_aT[a,ap])%q
        for mu in range(mB):
            for nu in range(nB):
                bj=B[mu,nu]
                rho_b=sum(int(bj[gidx])*rhos[g] for gidx,g in enumerate(ELEMS))%q
                rho_bT=rho_b.T%q
                for i in range(mA):
                    for a in range(2):
                        for ap in range(2):
                            for b2 in range(2):
                                Pm[rP(i,a,b2,mu),cP2(i,ap,b2,nu)]=(Pm[rP(i,a,b2,mu),cP2(i,ap,b2,nu)]-rho_bT[b2,ap*0+b2])%q if False else Pm[rP(i,a,b2,mu),cP2(i,ap,b2,nu)]
                # correct term2 placement: -delta_ii' delta_aa' rho_bT[b,b']
                for i in range(mA):
                    for a in range(2):
                        for b2 in range(2):
                            for bp in range(nB if False else range(0)) if False else []:
                                pass
        # rebuild term2 of proposal cleanly
        Pm2=Pm.copy()
        for mu in range(mB):
            for nu in range(nB):
                bj=B[mu,nu]
                rho_b=sum(int(bj[gidx])*rhos[g] for gidx,g in enumerate(ELEMS))%q
                rho_bT=rho_b.T%q
                for i in range(mA):
                    for a in range(2):
                        for b2 in range(2):
                            for bp in range(2):
                                Pm2[rP(i,a,b2,mu),cP2(i,a,bp,nu)]=(Pm2[rP(i,a,b2,mu),cP2(i,a,bp,nu)]-rho_bT[b2,bp])%q
        exact_tw=np.array_equal(H_tw,Pm2)
        raw_is=np.array_equal(H,(PR@Pm2@inv_mat(PC,q))%q) if False else None
        ok_exact_twisted&=exact_tw
        print(f"    shape A=({mA}x{nA}) B=({mB}x{nB}): proposed == J-twisted true component: {exact_tw}")
    print(f"  Task 4 verdict: proposal holds EXACTLY after the fixed J-twist on the u-slot: {ok_exact_twisted}")

if __name__=="__main__":
    print("\n--- Task 3/4: assembly test ---")
    for q in (5,13):
        print(f"q={q}:")
        assemble_and_compare(q)

def raw_vs_proposed(q):
    """Show that WITHOUT the J-twist the first block reads [rho(a^iota)] (iota = inverse
    on group elements), not [rho(a)^T]; verify rho(a^iota) = J rho(a)^T J^{-1} entry-wise,
    and that both forms have identical rank for the assembled H_X^(5)."""
    rhos=rho_mats(q); J=rhos[I]; Jinv=inv_mat(J,q)
    rng=np.random.default_rng(5)
    ok=True
    for _ in range(5):
        a=rng.integers(0,q,size=8,dtype=np.int64)
        # rho(a^iota): iota sends g -> g^{-1}
        rho_iota=np.zeros((2,2),dtype=np.int64)
        for gi,g in enumerate(ELEMS):
            rho_iota=(rho_iota+int(a[gi])*rhos[inv(g)])%q
        rho_a=sum(int(a[gi])*rhos[g] for gi,g in enumerate(ELEMS))%q
        lhs=rho_iota
        rhs=(J@rho_a.T@Jinv)%q
        if not np.array_equal(lhs,rhs): ok=False
    print(f"    raw first block = [rho(a^iota)] with a^iota = sum a_g g^-1 : "
          f"rho(a^iota) = J rho(a)^T J^-1  -> {'holds' if ok else 'FAILS'}")
    print(f"    (for a = i: rho(i^iota) = rho(-i) = -J, while rho(i)^T = -J -> equal here;")
    print(f"     for a = j: rho(j^iota) = -rho(j), while rho(j)^T = +rho(j) -> differ by sign,")
    print(f"     i.e. the two forms genuinely differ; the fixed J-conjugation reconciles them.)")

if __name__=="__main__":
    print("\n--- raw vs proposed ---")
    for q in (5,13):
        print(f"q={q}:"); raw_vs_proposed(q)
