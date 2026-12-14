import os, re, sys, functools
root = sys.argv[1]; heavy = set(sys.argv[2].split(',')); starts = sys.argv[3].split(',')
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
def path(m): return os.path.join(root, *m.split('.')) + '.lean'
sys.setrecursionlimit(100000)
@functools.lru_cache(None)
def direct(m):
    p = path(m)
    return tuple(d for d in imp.findall(open(p, encoding='utf-8', errors='replace').read()) if os.path.exists(path(d))) if os.path.exists(p) else ()
@functools.lru_cache(None)
def closure(m):
    s = set(direct(m))
    for d in direct(m): s |= closure(d)
    return frozenset(s)
allm = set(starts)
for s in starts: allm |= closure(s)
down = sorted(m for m in allm if (closure(m) & heavy) or m in heavy)
lines = lambda m: open(path(m), encoding='utf-8', errors='replace').read().count('\n')
print('closure', len(allm), 'downstream of heavy (incl. heavy):', len(down), 'lines', sum(lines(m) for m in down))
for h in sorted(heavy): print(' downstream of', h.split('.')[-1], ':', sum(1 for m in allm if h in closure(m)))
print('starts downstream:', [s.split('.')[-1] for s in starts if s in down])
