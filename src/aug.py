"""tau with prefix rows. T[M]=tau(M) known for M<N. rows: sum_{k|v, v<=kM} x_v >= tau(M)"""
import sys,json,highspy,numpy as np,time
sys.path.insert(0,'.'); from scan import quads
QA=quads(700)
def rows(N,T,kmax=8,skiptop=False):
    Q=[q for q in QA if q[3]<=N]; R=[(list(q),1) for q in Q]
    for k in range(1,kmax+1):
        for M in range(2,min(N//k,len(T)-1)+1):
            if T[M]>T[M-1] and T[M]>1: R.append(([k*j for j in range(1,M+1)],T[M]))
    return R
def mip(N,T,kmax=8,tl=600,pref=True):
    R=rows(N,T,kmax) if pref else [(list(q),1) for q in QA if q[3]<=N]
    V=sorted({v for q in QA if q[3]<=N for v in q}); ix={v:i for i,v in enumerate(V)}
    h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',1); h.setOptionValue('time_limit',float(tl)); h.setOptionValue('mip_abs_gap',0.99)
    for v in V: h.addVar(0,1)
    for i in range(len(V)): h.changeColCost(i,1.0); h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
    for r,b in R:
        c=[ix[v] for v in r if v in ix]; h.addRow(b,highspy.kHighsInf,len(c),np.array(c),np.ones(len(c)))
    h.run(); I=h.getInfo(); x=h.getSolution().col_value
    return int(round(I.objective_function_value)),int(np.ceil(I.mip_dual_bound-1e-6)),[v for i,v in enumerate(V) if x[i]>.5],I.mip_node_count
if __name__=='__main__':
    t0=time.time(); scratch=len(sys.argv)>1; T,D=([0],[]) if scratch else json.load(open('./T.json')); end=int(sys.argv[1]) if scratch else 700; wf=open('./wit%s.jsonl'%('0' if scratch else '1'),'a')
    for N in range(len(T),end+1):
        new=[q for q in QA if q[3]==N]
        if all(set(D)&set(q) for q in new): T.append(T[-1]); continue
        t=time.time(); u,l,D2,nn=mip(N,T); assert u==l,(N,l,u)
        T.append(u); D=D2; assert all(set(D)&set(q) for q in QA if q[3]<=N) and len(D)==u
        if N>200: print(N,'tau',u,'a',N-u,'JUMP' if u>T[-2] else '','nodes',nn,'%.1fs total %.0fs'%(time.time()-t,time.time()-t0),flush=True)
        wf.write(json.dumps([N,u,D])+'\n'); wf.flush()
        if not scratch: json.dump([T,D],open('./T.json','w'))
