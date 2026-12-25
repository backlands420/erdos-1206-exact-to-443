import sys,time,highspy,os
H=os.path.expanduser('~/rev1206/');sys.path.insert(0,H+'mine')
import checker as C
tau,_=C.load(H)
for N in map(int,sys.argv[2:]):
    Q=sorted(C.quads_direct(N));h=highspy.Highs();h.setOptionValue('output_flag',False)
    h.setOptionValue('threads',1);h.setOptionValue('time_limit',float(sys.argv[1]));h.setOptionValue('mip_abs_gap',0.99);h.setOptionValue('mip_rel_gap',0.0)
    for v in range(N): h.addCol(1.0,0.0,1.0,0,[],[]);h.changeColIntegrality(v,highspy.HighsVarType.kInteger)
    for q in Q: h.addRow(1.0,highspy.kHighsInf,len(q),[v-1 for v in q],[1.0]*len(q))
    t=time.time();h.run();i=h.getInfo();x=h.getSolution().col_value
    D={v+1 for v in range(N) if x[v]>.5};hit=all(D&set(q) for q in Q)
    print(N,h.modelStatusToString(h.getModelStatus()),'obj',i.objective_function_value,'bound %.4f'%i.mip_dual_bound,'nodes',i.mip_node_count,'|D|',len(D),'hits',hit,'table',tau[N],'%.0fs'%(time.time()-t),flush=True)
