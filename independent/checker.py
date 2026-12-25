#!/usr/bin/env python3
"""Independent exact checker. usage: python3 -I checker.py DIR [--only N,N,...]
DIR has table.json and certs/cN.json.gz. Integers, stdlib only. Exit 0 iff everything is proven."""
import sys, os, re, json, gzip, time
S = 10**6
class Bad(Exception): pass
def isint(x): return type(x) is int
def need(c, m):
    if not c: raise Bad(m)

def quads(maxn, enum_max=443):
    """rows in the order of FORMAT.txt"""
    enum_max = max(enum_max, maxn)  # (extension 25/12: enumeration must reach the table size)
    s = {}
    for a in range(1, enum_max+1):
        for b in range(a+1, enum_max+1):
            s.setdefault(a**3+b**3, []).append((a, b))
    q = []
    for v in s.values():
        for i, p in enumerate(v):
            for r in v[:i]: q.append(tuple(sorted(p+r)))
    q.sort(key=lambda t: t[3])
    return q

def quads_direct(maxn):
    """independent derivation, a=b allowed: set of element sets of all collisions"""
    s = {}
    for a in range(1, maxn+1):
        for b in range(a, maxn+1): s.setdefault(a**3+b**3, []).append((a, b))
    out = set()
    for v in s.values():
        for i in range(len(v)):
            for j in range(i): out.add(tuple(sorted(set(v[i]+v[j]))))
    return out

def check_cert(c, N, tau, Q):
    """raises Bad unless c proves tau(N) >= K+1 with K=tau(N)-1=tau(N-1), given tau(M), M<N. tau is 1-indexed"""
    need(c['N'] == N and isint(c['N']), 'N mismatch')
    K = c['K']
    need(isint(K) and K == tau[N]-1 and K == tau[N-1], 'K mismatch')
    return check_body(c, N, K, tau, Q)

def check_body(c, N, K, tau, Q):
    base = [q for q in Q if q[3] <= N]
    nq = len(base)
    rows = [([(v, 1) for v in q], 1) for q in base]
    for cut in c['cuts']:
        co = {}; rh = 0
        need(type(cut) is list, 'cut')
        for i in cut:
            need(isint(i) and 0 <= i < len(rows), 'cut index')
            r, h = rows[i]; rh += h
            for v, a in r: co[v] = co.get(v, 0)+a
        rows.append(([(v, (a+1)//2) for v, a in co.items()], (rh+1)//2))
    nc = len(rows)
    pre = []
    for p in c['prefix']:
        need(type(p) is list and len(p) == 2 and isint(p[0]) and isint(p[1]), 'prefix')
        k, M = p
        need(k >= 1 and 1 <= M < N and k*M <= N, 'prefix range')
        pre.append((k, M, tau[M]))
    nt = nc+len(pre)
    st = [0]*(N+1); st[0] = 2; st[N] = 2      # 0 free, 1 in D, 2 not in D
    stat = {'leaves': 0, 'nodes': 0, 'minmargin': None, 'cuts': nc-nq, 'prefix': len(pre), 'depth': 0, 'kgt1': sum(k > 1 for k, _, _ in pre)}
    nin = 0
    def leaf(L):
        co = [0]*(N+1); rh = 0; D = {}
        for e in L:
            need(type(e) is list and len(e) == 2, 'leaf entry')
            i, w = e
            need(isint(i) and isint(w) and 0 <= i < nt and w >= 0, 'leaf index/weight')
            if i < nq:
                a, b, x, d = base[i]
                co[a] += w; co[b] += w; co[x] += w; co[d] += w; rh += w
            elif i < nc:
                r, h = rows[i]; rh += w*h
                for v, a in r: co[v] += w*a
            else:
                k, M, h = pre[i-nc]; rh += w*h
                d = D.setdefault(k, {}); d[M] = d.get(M, 0)+w
        for k, d in D.items():
            acc = 0
            for j in range(max(d), 0, -1):
                acc += d.get(j, 0); co[k*j] += acc
        val = nin*S+rh
        for v in range(1, N+1):
            t = st[v]
            if t == 1: val -= co[v]
            elif t == 0 and co[v] > S: val -= co[v]-S
        m = val-K*S
        need(m > 0, 'leaf bound fails (%d)' % m)
        stat['leaves'] += 1
        if stat['minmargin'] is None or m < stat['minmargin']: stat['minmargin'] = m
    def walk(t, dep):
        nonlocal nin
        need(type(t) is list, 'tree')
        if not t or type(t[0]) is list: leaf(t); return
        need(len(t) == 3 and isint(t[0]), 'node')
        v = t[0]
        need(1 <= v <= N and st[v] == 0, 'branch on fixed/invalid variable')
        stat['nodes'] += 1; stat['depth'] = max(stat['depth'], dep+1)
        st[v] = 1; nin += 1; walk(t[1], dep+1)
        nin -= 1; st[v] = 2; walk(t[2], dep+1); st[v] = 0
    walk(c['tree'], 0)
    return stat

def load(d):
    t = json.load(open(os.path.join(d, 'table.json')))
    return [0]+t['tau'], {int(k): v for k, v in t['witnesses'].items()}

def check_witnesses(tau, wit):
    """direct Sidon test of the complement for every N, sums a<=b"""
    top = len(tau)-1; prev = 0
    for N0 in sorted(wit):
        D = set(wit[N0]); need(all(isint(v) and 1 <= v <= N0 for v in D), 'witness range')
        for N in range(prev+1, N0+1):
            need(N <= top and sum(v <= N for v in D) <= tau[N], 'witness size at %d' % N)
        # A for smaller N is a subset of A for N0, so one test at N0 is enough
        A = [v for v in range(1, N0+1) if v not in D]
        n = len(A); s = {A[i]**3+A[j]**3 for i in range(n) for j in range(i, n)}
        need(len(s) == n*(n+1)//2, 'witness %d not Sidon' % N0)
        prev = N0
    need(prev == top, 'witnesses stop at %d' % prev)

def main():
    d = sys.argv[1]; only = None
    if '--only' in sys.argv: only = set(map(int, sys.argv[sys.argv.index('--only')+1].split(',')))
    sys.setrecursionlimit(20000)
    tau, wit = load(d); top = len(tau)-1
    need(tau[1] == 0 and all(isint(t) for t in tau), 'tau(1)')
    need(all(tau[n]-tau[n-1] in (0, 1) for n in range(1, top+1)), 'tau steps')
    Q = quads(top)
    need({q for q in Q if q[3] <= top} == quads_direct(top) and len(set(Q)) == len(Q) and all(len(set(q)) == 4 for q in Q), 'quadruple list')
    print('quadruples', len(Q), 'all with 4 distinct entries; no a=b collision', flush=True)
    check_witnesses(tau, wit); print('witnesses OK for N=1..%d (%d sets)' % (top, len(wit)), flush=True)
    jumps = [n for n in range(1, top+1) if tau[n] > tau[n-1]]
    names = {int(m.group(1)) for m in (re.fullmatch(r'c(\d+)\.json\.gz', f) for f in os.listdir(os.path.join(d, 'certs'))) if m}
    print('jumps', len(jumps), 'certs', len(names), 'extra', sorted(names-set(jumps)), flush=True)
    missing = [n for n in jumps if n not in names]; bad = []; good = []
    for n in jumps:
        if n in missing or (only and n not in only): continue
        t0 = time.time()
        try:
            with gzip.open(os.path.join(d, 'certs', 'c%d.json.gz' % n), 'rt') as f: c = json.load(f)
            r = check_cert(c, n, tau, Q); good.append(n); del c
            print('N', n, 'tau', tau[n], 'OK', r, '%.1fs' % (time.time()-t0), flush=True)
        except Exception as e:
            bad.append(n); print('N', n, 'REJECTED', type(e).__name__, e, flush=True)
    hole = min([n for n in jumps if n not in good], default=top+1)
    print('accepted', len(good), 'rejected', bad, 'missing', missing)
    print('tau proven unconditionally for N = 1..%d%s' % (hole-1, '' if hole > top else '; accepted certificates above that are conditional on the holes'))
    return 0 if hole > top else 1
if __name__ == '__main__': sys.exit(main())
