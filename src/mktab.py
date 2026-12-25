import json,sys; sys.path.insert(0,'.'); from scan import quads
NM=int(sys.argv[1]); T=json.load(open('./T.json'))[0]; assert len(T)>NM
S=[json.loads(l) for f in('wit0.jsonl','wit1.jsonl') for l in open('./'+f)]
Q=quads(NM); W={}; S.sort()
# last witness valid just before each jump, plus one for NM
ends=[j-1 for j in range(2,NM+1) if T[j]>T[j-1]]+[NM]
for e in ends:
    ok=None
    for N,u,D in S:
        if N<=e and u==T[e] and all(set(D)&set(q) for q in Q if q[3]<=e): ok=D
    if T[e]==0: ok=[]
    assert ok is not None,e; W[e]=sorted(ok)
json.dump({'tau':T[1:NM+1],'witnesses':W},open(sys.argv[2],'w'))
print('ok',NM,'a=',NM-T[NM],len(W))
