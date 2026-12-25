import sys,os,copy,random,gzip,json,collections
H=os.path.expanduser('~/rev1206/');sys.path.insert(0,H+'mine');sys.setrecursionlimit(20000)
import checker as C
tau,wit=C.load(H);Q=C.quads(443);random.seed(5)
def isleaf(t): return not t or type(t[0]) is list
def leaves(t,o):
    if isleaf(t): o.append(t)
    else: leaves(t[1],o);leaves(t[2],o)
    return o
res=collections.defaultdict(list)
for N in [24,60,113,144,166,210,224,268,304,353,375,410,425]:
    c0=json.load(gzip.open(H+'certs/c%d.json.gz'%N,'rt'))
    def t(name,f,body=False,tt=None):
        c=copy.deepcopy(c0)
        try:
            c=f(c) or c
        except (IndexError,ValueError,StopIteration): return
        try:
            (C.check_body(c,N,tau[N],tau,Q) if body else C.check_cert(c,N,tt or tau,Q)); res[name].append((N,'ACCEPTED'))
        except C.Bad as e: res[name].append((N,'rej'))
    def scale(c):
        for l in leaves(c['tree'],[]):
            for e in l: e[1]=e[1]*9//10
    def one(c):
        l=max(random.choice(leaves(c['tree'],[])),key=lambda e:e[1]);l[1]=0
    def onelow(c):
        l=max(random.choice(leaves(c['tree'],[])),key=lambda e:e[1]);l[1]=l[1]//2
    def empty(c): del random.choice(leaves(c['tree'],[]))[:]
    def rmp(c): del c['prefix'][len(c['prefix'])//2]
    def rmp0(c): del c['prefix'][-1]
    def rmcut(c): del c['cuts'][0]
    def dropcut(c): c['cuts'][-1].pop()
    def fwd(c): c['cuts'][0].append(len([q for q in Q if q[3]<=N])+len(c['cuts'])+3)
    def K(d):
        def f(c): c['K']+=d
        return f
    def Nn(c): c['N']+=1
    def self_(c): c['prefix'][-1]=[1,N]
    def big(c): c['prefix'][-1]=[2,N//2+1]
    def neg(c):
        l=random.choice(leaves(c['tree'],[]));l[0][1]=-1
    def negi(c):
        l=random.choice(leaves(c['tree'],[]));l[0][0]=-1
    def flt(c):
        l=random.choice(leaves(c['tree'],[]));l[0][1]=float(l[0][1])
    def boolw(c):
        l=random.choice(leaves(c['tree'],[]));l[0][1]=True
    def swap(c):
        if isleaf(c['tree']): raise ValueError
        a=c['tree'];a[1],a[2]=a[2],a[1]
    def prune(c):
        if isleaf(c['tree']): raise ValueError
        c['tree']=c['tree'][1]
    def prune0(c):
        if isleaf(c['tree']): raise ValueError
        c['tree']=c['tree'][2]
    def br(c): c['tree']=[N,[],c['tree']]
    for n,f in dict(weights_x0_9=scale,largest_weight_0=one,largest_weight_half=onelow,leaf_emptied=empty,prefix_mid_removed=rmp,prefix_last_removed=rmp0,cut0_removed=rmcut,cut_shortened=dropcut,cut_forward=fwd,K_plus=K(1),K_minus=K(-1),N_plus=Nn,circular_prefix=self_,prefix_beyond_N=big,neg_weight=neg,neg_index=negi,float_w=flt,bool_w=boolw,children_swapped=swap,only_x1_branch=prune,only_x0_branch=prune0,branch_on_N=br).items(): t(n,f)
    t('claim_one_more(true bound exceeded)',lambda c:None,body=True)
    lo=[max(0,x-1) for x in tau];lo[N]=tau[N];lo[N-1]=tau[N-1]
    t('tau(M)_lowered_by_1',lambda c:None,tt=lo)
for n,r in res.items(): print('%-38s rejected %d/%d'%(n,sum(x[1]=='rej' for x in r),len(r)),'accepted at',[x[0] for x in r if x[1]!='rej'])
# witnesses
rej=tot=0
for k in wit:
    for v in wit[k]:
        w=dict(wit);w[k]=[u for u in wit[k] if u!=v];tot+=1
        try:C.check_witnesses(tau,{**w}) if tot%25==0 else None
        except C.Bad: rej+=1
print('witness element removed: rejected',rej,'of',tot//25)
b=list(tau);b[300]-=1
try:C.check_witnesses(b,wit);print('lowered tau ACCEPTED')
except C.Bad as e:print('lowered tau rejected:',e)
