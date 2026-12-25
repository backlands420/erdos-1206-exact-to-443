import sys,time,collections
from ortools.sat.python import cp_model
def quads(M):
    d=collections.defaultdict(list)
    for a in range(1,M+1):
        for b in range(a+1,M+1): d[a**3+b**3].append((a,b))
    q=[]
    for v in d.values():
        for i in range(len(v)):
            for j in range(i): q.append(tuple(sorted(v[i]+v[j])))
    return sorted(q,key=lambda t:t[3])
def solve(Q,N,workers,tl,want=None,cap=None):
    E=[q for q in Q if q[3]<=N]
    m=cp_model.CpModel(); vs=sorted({x for q in E for x in q}); X={v:m.NewBoolVar(str(v)) for v in vs}
    for q in E: m.AddBoolOr([X[v] for v in q])
    if cap is not None: m.Add(sum(X.values())<=cap)
    else: m.Minimize(sum(X.values()))
    s=cp_model.CpSolver(); s.parameters.num_workers=workers; s.parameters.max_time_in_seconds=tl
    r=s.Solve(m); return s.StatusName(r),(sorted(v for v in vs if s.Value(X[v])) if r in(cp_model.OPTIMAL,cp_model.FEASIBLE) else None),len(E),s.WallTime()
if __name__=='__main__':
    lo,hi,w,tl=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); Q=quads(hi)
    st,D,ne,t=solve(Q,lo,w,tl); print(lo,st,len(D),'a=',lo-len(D),ne,'%.1fs'%t,flush=True); tau=len(D)
    for N in range(lo+1,hi+1):
        E=[q for q in Q if q[3]==N]
        S=set(D)
        if all(S&set(q) for q in E): continue
        st,D2,ne,t=solve(Q,N,w,tl,cap=tau)
        if st in('OPTIMAL','FEASIBLE'): D=D2; print(N,'same',tau,ne,'%.1fs'%t,flush=True); continue
        if st=='INFEASIBLE': tau+=1; D=D+[N]; assert all(set(D)&set(q) for q in Q if q[3]<=N); print(N,'JUMP tau',tau,'a=',N-tau,ne,'%.1fs'%t,flush=True); continue
        print(N,st,'stuck',ne,'%.1fs'%t); break
