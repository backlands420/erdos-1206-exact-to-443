#!/usr/bin/env python3
"""Exact checker (standard library, integers only) for the table of tau(N), a(N) = N - tau(N).
A set A of {1..N} has Sidon cubes iff its complement D meets every quadruple {a,b,c,d}, a^3+b^3=c^3+d^3.
tau(N) = least |D|.  Upper bounds: explicit sets D.  Lower bounds: one certificate per jump of tau.
Certificate for N (claims tau(N) >= K+1, using the already checked values tau(M), M < N):
  suppose D has |D| <= K.  Then N is not in D, since D-{N} would otherwise be a (K-1)-set for N-1.
  rows, all of the form sum coef*x >= rhs, valid for the indicator vector x of D:
    quadruples (rhs 1); prefix rows (k,M): sum_{j<=M} x_{kj} >= tau(M), kM <= N, M < N
    cuts: half the sum of a set of earlier rows, coefficients and right side rounded up.
  tree: [v, subtree with x_v=1, subtree with x_v=0]; leaf: weights w>=0 on rows (scale 10^6) with
    |In| + sum w(rhs - coef(In)) - sum_{free v} max(0, sum w coef_v - 1) > K."""
import sys,json,gzip,os,collections
sys.setrecursionlimit(100000)
here=os.path.dirname(os.path.abspath(__file__)); tab=json.load(open(os.path.join(here,'table.json')))
T=[0]+tab['tau']; NM=len(T)-1; D=10**6
s=collections.defaultdict(list)
for a in range(1,NM+1):
    for b in range(a+1,NM+1): s[a**3+b**3].append((a,b))
Q=sorted((tuple(sorted(p+q)) for v in s.values() for i,p in enumerate(v) for q in v[:i]),key=lambda q:q[3])
assert all(len(set(q))==4 for q in Q)
# upper bounds: each witness covers all N from its start until the next one
W={int(k):v for k,v in tab['witnesses'].items()}; ups=sorted(W)
for N in range(1,NM+1):
    k=[u for u in ups if u>=N]; d=[x for x in W[k[0]] if x<=N]; assert len(d)<=T[N],N
for u in ups:
    S=set(W[u]); assert all(S&set(q) for q in Q if q[3]<=u),u
print('upper bounds tau(N) <= T[N] verified for N <=',NM,'with',len(W),'witness sets',flush=True)
only=set(map(int,sys.argv[1:])); jumps=[n for n in range(1,NM+1) if T[n]>T[n-1]]; tot=0
assert T[1]==0 and all(0<=T[n]-T[n-1]<=1 for n in range(1,NM+1))
for N in jumps:
    if only and N not in only: continue
    c=json.load(gzip.open(os.path.join(here,'certs','c%d.json.gz'%N),'rt')); K=c['K']; assert c['N']==N and K==T[N]-1
    R=[({v:1 for v in q},1) for q in Q if q[3]<=N]
    for sup in c['cuts']:
        assert len(set(sup))==len(sup) and all(0<=i<len(R) for i in sup)
        co=collections.Counter(); b=0
        for i in sup:
            b+=R[i][1]
            for v,a in R[i][0].items(): co[v]+=a
        R.append(({v:(a+1)//2 for v,a in co.items()},(b+1)//2))
    for k,M in c['prefix']:
        assert k>=1 and 1<=M<N and k*M<=N; R.append(({k*j:1 for j in range(1,M+1)},T[M]))
    n=0
    def rec(t,In,Out):
        global n
        n+=1
        if t and isinstance(t[0],int):
            v,l,r=t; assert 1<=v<=N and v not in In and v not in Out
            rec(l,In|{v},Out); rec(r,In,Out|{v}); return
        z=D*len(In); col={}
        for i,w in t:
            assert isinstance(w,int) and w>=0 and i>=0; co,b=R[i]; z+=w*b
            for v,a in co.items():
                if v in In: z-=w*a
                elif v not in Out: col[v]=col.get(v,0)+w*a
        z-=sum(x-D for x in col.values() if x>D)
        assert z>D*K,(N,'leaf fails')
    rec(c['tree'],frozenset(),frozenset([N])); tot+=n
    print('tau(%d) >= %d: ok, %d nodes, %d cuts'%(N,T[N],n,len(c['cuts'])),flush=True)
print('all lower bounds verified' if not only else 'selected certificates verified','; nodes',tot)
