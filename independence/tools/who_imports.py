import os, re, sys
root, target = sys.argv[1], sys.argv[2]; starts = sys.argv[3:]
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
def path(m): return os.path.join(root, *m.split('.')) + '.lean'
deps = {}
def get(m):
    if m in deps: return deps[m]
    p = path(m); deps[m] = [d for d in imp.findall(open(p, encoding='utf-8', errors='replace').read())] if os.path.exists(p) else []
    return deps[m]
for s in starts:
    # BFS with parent pointers to find a chain s -> target
    par = {s: None}; q = [s]; found = False
    while q:
        m = q.pop(0)
        if m == target: found = True; break
        for d in get(m):
            if d not in par and os.path.exists(path(d)): par[d] = m; q.append(d)
    if found:
        ch = []; m = target
        while m: ch.append(m); m = par[m]
        print(s.split('.')[-1], 'CHAIN:', ' -> '.join(x.replace('OAI.NumberTheory.Transcendence.', '') for x in reversed(ch)))
    else: print(s.split('.')[-1], 'no')
