"""Certificate that tau(N) >= T[N] given tau(M)>=T[M] for M<N.  python3 cert.py N"""
import sys,json,time,gzip,numpy as np,highspy
sys.path.insert(0,'.')
from scan import quads
sys.setrecursionlimit(10000)
INF=highspy.kHighsInf
class LP:
    def __init__(s,N,R):
        s.N=N; h=s.h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',1); h.setOptionValue('presolve','off')
        for i in range(N): h.addVar(0,1); h.changeColCost(i,1.0)
        h.addVar(0,INF); h.changeColCost(N,3000.0)
        for r in R: s.add(r)
    def add(s,r):
        c,b=r; idx=np.array([v-1 for v in c]+[s.N]); s.h.addRow(float(b),INF,len(idx),idx,np.array(list(c.values())+[1.0],dtype=float))
    def bnd(s,v,lo,hi): s.h.changeColBounds(v-1,lo,hi)
    def solve(s): s.h.run(); return s.h.getInfo().objective_function_value
    def sol(s): z=s.h.getSolution(); return np.array(z.col_value),np.array(z.row_dual)
def rowlist(N,T,kmax):
    Q=[q for q in quads(N)]; R=[({v:1 for v in q},1) for q in Q]; P=[]
    for k in range(1,kmax+1):
        for M in range(2,min(N//k,N-1)+1):
            if T[M]>T[M-1] and T[M]>1: P.append((k,M)); 
    return Q,R,P
def halfcuts(R,x,maxn=60):
    """R rows (dict,b) ; returns list of (support rows) giving violated cuts sum/2 rounded up"""
    n=len(x)-1; act=[]; 
    for i,(c,b) in enumerate(R):
        s=sum(a*x[v-1] for v,a in c.items())-b
        if s<0.45: act.append((max(s,0),i))
    act.sort(); cols=[j for j in range(n) if x[j]>1e-7]; cols.sort(key=lambda j:-x[j]); pos={j:k for k,j in enumerate(cols)}; m=len(act)
    rowsb=[]
    for s,i in act:
        w=0
        for v,a in R[i][0].items():
            if a&1 and v-1 in pos: w|=1<<pos[v-1]
        rowsb.append([w,R[i][1]&1,s,{i}])
    out=[]
    def viol(r):
        z=r[2]; w=r[0]
        while w: k=(w&-w).bit_length()-1; w&=w-1; z+=x[cols[k]]
        return z
    for k in range(len(cols)):
        piv=None
        for r in rowsb:
            if r[0]>>k&1 and (piv is None or r[2]<piv[2]): piv=r
        if piv is None: continue
        rowsb.remove(piv)
        if piv[1] and viol(piv)<0.98: out.append((viol(piv),frozenset(piv[3])))
        for r in rowsb:
            if r[0]>>k&1: r[0]^=piv[0]; r[1]^=piv[1]; r[2]+=piv[2]; r[3]=r[3]^piv[3]
        for r in rowsb:
            if r[1] and bin(r[0]).count('1')<40:
                z=viol(r)
                if z<0.95: out.append((z,frozenset(r[3])))
        rowsb=[r for r in rowsb if r[2]<1]
    out=sorted(set(out),key=lambda t:t[0]); return [c for z,c in out[:maxn]]
def mkcut(R,sup):
    c={}; b=0
    for i in sup:
        for v,a in R[i][0].items(): c[v]=c.get(v,0)+a
        b+=R[i][1]
    return {v:(a+1)//2 for v,a in c.items()},(b+1)//2
class Cert:
    def __init__(s,N,T,kmax=8,rounds=25,verbose=True):
        s.N=N; s.K=T[N]-1; s.T=T; Q,R,P=rowlist(N,T,kmax); s.R=list(R); s.P=P
        A=LP(N,R); s.cuts=[]; A.bnd(N,0,0); t=time.time(); 
        for it in range(rounds):
            v=A.solve(); x,_=A.sol(); cs=halfcuts(s.R,x,80); new=0
            for sup in cs:
                c=mkcut(s.R,sup)
                if sum(a*x[u-1] for u,a in c[0].items())<c[1]-0.01 and new<40: s.cuts.append(sorted(sup)); s.R.append(c); A.add(c); new+=1
            if verbose and it%6==0: print('  round',it,'%.3f'%v,'cuts',len(s.cuts),flush=True)
            if not new: break
        s.root=A.solve(); _,d=A.sol()
        s.nq=len(R); s.npre=len(P)
        # keep only cuts tight at the end (and their ancestors)
        keep=set(); st=[i for i in range(len(R),len(s.R)) if d[i]>1e-9]
        while st:
            i=st.pop()
            if i in keep or i<len(R): continue
            keep.add(i); st+=s.cuts[i-len(R)]
        ren={i:i for i in range(len(R))}; RR=list(R); cc=[]
        for i in sorted(keep): ren[i]=len(RR); RR.append(s.R[i]); cc.append([ren[j] for j in s.cuts[i-len(R)]])
        s.cuts=cc; s.A=LP(N,RR); s.A.bnd(N,0,0); s.R=RR+[({k*j:1 for j in range(1,M+1)},T[M]) for k,M in P]
        s.B=LP(N,s.R); s.B.bnd(N,0,0); s.nodes=0; s.t0=time.time()
        if verbose: print('N',N,'K',s.K,'root A %.3f'%s.root,'kept cuts',len(cc),'prefix rows',len(P),'setup %.1fs'%(time.time()-t),flush=True)
    def leaf(s,In,Out,d):
        D=10**6; W=[(i,int(round(w*D))) for i,w in enumerate(d) if w>1e-7]; W=[(i,w) for i,w in W if w>0]
        if s.check(In,Out,W,D): return [[i,w] for i,w in W]
        return None
    def check(s,In,Out,W,D):
        tot=D*len(In); col={}
        for i,w in W:
            c,b=s.R[i]; tot+=w*(b-sum(a for v,a in c.items() if v in In))
            for v,a in c.items():
                if v not in In and v not in Out: col[v]=col.get(v,0)+w*a
        tot-=sum(z-D for z in col.values() if z>D)
        return tot>D*s.K
    def fix(s,v,lo,hi): s.A.bnd(v,lo,hi); s.B.bnd(v,lo,hi)
    def sep(s,x,dep):
        # separate on the full row set at a node; cuts are globally valid
        new=0
        for sup in halfcuts(s.R,x,30):
            c=mkcut(s.R,sup)
            if sum(a*x[u-1] for u,a in c[0].items())<c[1]-0.03 and new<15:
                s.cuts2.append(sorted(sup)); s.R.append(c); s.B.add(c)
                if len(c[0])<250: s.A.add(c)
                new+=1
        return new
    def rec(s,In,Out,dep=0):
        s.nodes+=1
        if s.nodes%2000==0: print('  nodes',s.nodes,'%.0fs'%(time.time()-s.t0),len(In),len(Out),flush=True)
        v=s.B.solve(); x,d=s.B.sol()
        if v>s.K+1e-5:
            L=s.leaf(In,Out,d)
            if L is not None: return L
        if dep<=s.sd and len(s.cuts2)<s.maxc:
            for _ in range(3 if dep else 8):
                if not s.sep(x,dep): break
                v=s.B.solve(); x,d=s.B.sol()
                if v>s.K+1e-5:
                    L=s.leaf(In,Out,d)
                    if L is not None: return L
        fr=[(min(x[j],1-x[j]),j+1) for j in range(s.N) if 1e-6<x[j]<1-1e-6]
        if not fr:
            if max(x[s.N],0)<1e-6 and v<=s.K+1e-5: raise RuntimeError('hitting set of size K found: '+str([j+1 for j in range(s.N) if x[j]>.5]))
            fr=[(0,j+1) for j in range(s.N) if j+1 not in In and j+1 not in Out][:3]
        base=s.A.solve(); bs=s.A.h.getBasis(); fr.sort(reverse=True); best=None
        s.A.h.setOptionValue('simplex_iteration_limit',s.il)
        for _,j in fr[:s.nc]:
            s.A.bnd(j,1,1); s.A.h.setBasis(bs); a=s.A.solve()-base; s.A.bnd(j,0,0); s.A.h.setBasis(bs); b=s.A.solve()-base; s.A.bnd(j,0,1)
            sc=max(a,1e-3)*max(b,1e-3)
            if best is None or sc>best[0]: best=(sc,j)
        s.A.h.setOptionValue('simplex_iteration_limit',10**9); s.A.h.setBasis(bs); j=best[1]
        s.fix(j,1,1); l=s.rec(In|{j},Out,dep+1); s.fix(j,0,0); r=s.rec(In,Out|{j},dep+1); s.fix(j,0,1)
        return [j,l,r]
    def run(s,nc=8,sd=7,maxc=500): s.nc=int(__import__('os').environ.get('NC','8')); s.il=int(__import__('os').environ.get('IL','30')); s.sd=sd; s.maxc=maxc; s.cuts2=[]; return s.rec(frozenset(),frozenset([s.N]))
if __name__=='__main__':
    T=json.load(open('./T.json'))[0]
    for N in map(int,sys.argv[1:]):
        C=Cert(N,T); t=time.time(); tree=C.run(sd=int(__import__('os').environ.get('SD','7')),maxc=int(__import__('os').environ.get('MC','500'))); print('N',N,'done nodes',C.nodes,'%.1fs'%(time.time()-t),flush=True)
        json.dump({'N':N,'K':C.K,'cuts':C.cuts,'prefix':C.P,'tree':tree},gzip.open(__import__('os').environ.get('OD','./certs')+f'/c{N}.json.gz','wt'),separators=(',',':'))
