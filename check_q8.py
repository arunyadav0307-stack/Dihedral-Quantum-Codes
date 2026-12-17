import numpy as np
def mat_mod(A, q): return np.mod(A.astype(np.int64), q)

def q8_mul(a,b):
    sa = 1 if not a.startswith('-') else -1; ba=a.lstrip('-')
    sb = 1 if not b.startswith('-') else -1; bb=b.lstrip('-')
    tbl={('1','1'):'1',('1','i'):'i',('1','j'):'j',('1','k'):'k',
      ('i','1'):'i',('i','i'):'-1',('i','j'):'k',('i','k'):'-j',
      ('j','1'):'j',('j','i'):'-k',('j','j'):'-1',('j','k'):'i',
      ('k','1'):'k',('k','i'):'j',('k','j'):'-i',('k','k'):'-1'}
    p=tbl[(ba,bb)]; s=sa*sb
    if p.startswith('-'): p=p[1:]; s=-s
    if s<0: p='-'+p
    return p
Q8=['1','i','-1','-i','j','-j','k','-k']

D8=['1','r','r2','r3','s','sr','sr2','sr3']
def d8_parse(x):
    if x=='1': return (0,0)
    if 's' not in x:
        if x=='r': return (1,0)
        return (int(x[1:])%4,0)
    rest=x[1:]
    if rest=='': return (0,1)
    if rest=='r': return (1,1)
    if rest.startswith('r'): rest=rest[1:]
    return (int(rest)%4,1)
def d8_mul(a,b):
    pr,ps=d8_parse(a); qr,qs=d8_parse(b)
    if ps==0 and qs==0:
        e=(pr+qr)%4; return '1' if e==0 else ('r' if e==1 else 'r'+str(e))
    if ps==0 and qs==1:
        e=(qr-pr)%4; return 's' if e==0 else ('sr' if e==1 else 'sr'+str(e))
    if ps==1 and qs==0:
        e=(pr+qr)%4; return 's' if e==0 else ('sr' if e==1 else 'sr'+str(e))
    e=(qr-pr)%4; return '1' if e==0 else ('r' if e==1 else 'r'+str(e))

def reg_rep(group,mul,q):
    n=len(group); idx={g:i for i,g in enumerate(group)}; R={}
    for g in group:
        M=np.zeros((n,n),dtype=np.int64)
        for h in group: M[idx[mul(g,h)],idx[h]]=1
        R[g]=mat_mod(M,q)
    return R,idx

def chars_Q8():
    res=[]
    for ei in [1,-1]:
        for ej in [1,-1]:
            ch={}
            for g in Q8:
                if g=='1': ch[g]=1
                elif g=='-1': ch[g]=1
                elif g=='i': ch[g]=ei
                elif g=='-i': ch[g]=ei
                elif g=='j': ch[g]=ej
                elif g=='-j': ch[g]=ej
                elif g=='k': ch[g]=ei*ej
                elif g=='-k': ch[g]=ei*ej
            res.append((1,ch))
    ch2={g:(2 if g=='1' else (-2 if g=='-1' else 0)) for g in Q8}
    res.append((2,ch2)); return res

def chars_D8():
    res=[]
    for er in [1,-1]:
        for es in [1,-1]:
            ch={}
            for g in D8:
                if g=='1': ch[g]=1
                elif g=='r2': ch[g]=1
                elif g=='r': ch[g]=er
                elif g=='r3': ch[g]=er
                elif g=='s': ch[g]=es
                elif g=='sr': ch[g]=es*er
                elif g=='sr2': ch[g]=es
                elif g=='sr3': ch[g]=es*er
            res.append((1,ch))
    ch2={g:(2 if g=='1' else (-2 if g=='r2' else 0)) for g in D8}
    res.append((2,ch2)); return res

def analyze(group,mul,chars,q):
    R,idx=reg_rep(group,mul,q); n=len(group)
    inv={}
    for g in group:
        for h in group:
            if mul(g,h)=='1' and mul(h,g)=='1': inv[g]=h
    out=[]
    for d,ch in chars:
        c=np.zeros(n,dtype=np.int64)
        for g in group: c[idx[g]]=ch[inv[g]]%q
        M=np.zeros((n,n),dtype=np.int64)
        for g in group: M=(M+c[idx[g]]*R[g])%q
        M=mat_mod(M,q)
        rank=int(np.linalg.matrix_rank(M%q))
        comm=True
        for g in group[1:]:
            for h in group[1:]:
                Ag=mat_mod(M@R[g]@M,q); Ah=mat_mod(M@R[h]@M,q)
                if not np.array_equal(mat_mod(Ag@Ah,q),mat_mod(Ah@Ag,q)):
                    comm=False; break
            if not comm: break
        out.append((d,rank,'C' if comm else 'NC'))
    return out

for q in [5,11,13,17,19]:
    sq = (-1%q) in [ (x*x)%q for x in range(q)]
    print(f"q={q}: -1 square? {sq}")
    print("  Q8:", analyze(Q8,q8_mul,chars_Q8(),q))
    print("  D8:", analyze(D8,d8_mul,chars_D8(),q))
