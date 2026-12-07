# Search for an arbitrary order of the lattice points of cP whose placing triangulation
# is unimodular and lex-VD.  Points are placed smallest first; the last placed is the largest variable.
import sys, random, time, itertools
from fractions import Fraction
from math import gcd
from functools import lru_cache
sys.setrecursionlimit(100000)
P=[(1,3,1),(0,0,0),(0,0,1),(1,2,1),(1,0,2),(2,1,0),(1,1,0),(1,1,1)]
c=int(sys.argv[1]); seed=int(sys.argv[2]); tlimit=float(sys.argv[3])
random.seed(seed); MODE=int(sys.argv[4])
pts=set()
for comb in itertools.combinations_with_replacement(P,c):
    pts.add(tuple(sum(x) for x in zip(*comb)))
pts=sorted(pts); N=len(pts)
def sub(a,b): return (a[0]-b[0],a[1]-b[1],a[2]-b[2])
def det3(a,b,cc): return a[0]*(b[1]*cc[2]-b[2]*cc[1])-a[1]*(b[0]*cc[2]-b[2]*cc[0])+a[2]*(b[0]*cc[1]-b[1]*cc[0])
def minors_gcd(vs):
    k=len(vs)
    if k==0: return 1
    if k==1: return gcd(gcd(abs(vs[0][0]),abs(vs[0][1])),abs(vs[0][2]))
    if k==2:
        a,b=vs; m=[a[0]*b[1]-a[1]*b[0],a[0]*b[2]-a[2]*b[0],a[1]*b[2]-a[2]*b[1]]
        return gcd(gcd(abs(m[0]),abs(m[1])),abs(m[2]))
    return abs(det3(*vs))
def solve(basis,v):
    # coefficients of v in basis (list of k indep vectors in Z^3), or None if not in span
    k=len(basis)
    M=[[Fraction(basis[j][i]) for j in range(k)]+[Fraction(v[i])] for i in range(3)]
    r=0; piv=[]
    for col in range(k):
        pr=next((i for i in range(r,3) if M[i][col]!=0),None)
        if pr is None: return None
        M[r],M[pr]=M[pr],M[r]
        M[r]=[x/M[r][col] for x in M[r]]
        for i in range(3):
            if i!=r and M[i][col]!=0:
                f=M[i][col]; M[i]=[x-f*y for x,y in zip(M[i],M[r])]
        piv.append(col); r+=1
    for i in range(r,3):
        if M[i][k]!=0: return None
    return [M[i][k] for i in range(k)]
def lexvd(facets,rank):
    memo={}
    def rec(F):
        if len(F)<=1: return True
        if F in memo: return memo[F]
        y=max(set().union(*F),key=lambda u:rank[u])
        withy=[f for f in F if y in f]; wo=[f for f in F if y not in f]
        link=frozenset(f-{y} for f in withy)
        if not wo: res=rec(link)
        else:
            res=all(any(g<=h for h in wo) for g in link) and rec(link) and rec(frozenset(wo))
        memo[F]=res; return res
    return rec(frozenset(facets))
def place(simp,k,p,rank):
    """simp: list of frozensets (maximal simplices, dim k). returns (newsimp,newk) or None"""
    if not simp: return [frozenset([p])],0
    s0=sorted(simp[0]); base=s0[0]; basis=[sub(q,base) for q in s0[1:]]
    co=solve(basis,sub(p,base)) if k>0 else (None if p!=base else [])
    if co is None:
        if k==3: return None
        new=[s|{p} for s in simp]
        for s in new:
            t=sorted(s); 
            if minors_gcd([sub(q,t[0]) for q in t[1:]])!=1: return None
        return new,k+1
    # p in affine hull: visible boundary facets
    cnt={}
    for s in simp:
        for q in s:
            f=s-{q}; cnt.setdefault(f,[]).append(q)
    vis=[]
    for f,qs in cnt.items():
        if len(qs)!=1: continue
        q=qs[0]; t=sorted(f)
        if k==3:
            a,b,cc=t; d1=det3(sub(b,a),sub(cc,a),sub(q,a)); d2=det3(sub(b,a),sub(cc,a),sub(p,a))
            if d1*d2<0:
                if abs(d2)!=1: return None
                vis.append(f)
        else:
            bs=[sub(x,t[0]) for x in t[1:]]+[sub(q,t[0])]
            cf=solve(bs,sub(p,t[0]))
            if cf[-1]<0:
                if minors_gcd([sub(x,t[0]) for x in t[1:]]+[sub(p,t[0])])!=1: return None
                vis.append(f)
    if not vis: return 'DEAD' if k==3 else None
    if not lexvd(vis,rank): return None
    return simp+[f|{p} for f in vis],k
t0=time.time(); nodes=0; best=0
def dfs(order,simp,k,rank):
    global nodes,best
    nodes+=1
    if time.time()-t0>tlimit: return None
    if len(order)==N: return order
    if len(order)>best:
        best=len(order); pass
    rem=[p for p in pts if p not in rank]
    opts=[]
    for p in rem:
        r=place(simp,k,p,rank)
        if r=='DEAD': return None
        if r is None: continue
        opts.append((p,r))
    random.shuffle(opts)
    # heuristic: prefer points creating few new simplices
    if MODE==1: opts.sort(key=lambda o:len(o[1][0])-len(simp))
    for p,(ns,nk) in opts:
        rank[p]=len(order)
        res=dfs(order+[p],ns,nk,rank)
        del rank[p]
        if res is not None: return res
        if time.time()-t0>tlimit: return None
    return None
print("c=%d, %d lattice points"%(c,N))
res=dfs([],[],-1,{})
print("nodes",nodes,"time %.1f"%(time.time()-t0))
if res:
    print("FOUND order (smallest first, i.e. order of placement):"); print(res)
else: print("not found (best depth %d of %d)"%(best,N))
