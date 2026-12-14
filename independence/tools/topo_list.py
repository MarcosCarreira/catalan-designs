import os, re, sys, functools
root = sys.argv[1]; mods = sys.argv[2].split(',')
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
S = set(mods); order = []
rem = set(mods)
while rem:
    ready = sorted(m for m in rem if not (closure(m) & (rem - {m})))
    order += ready; rem -= set(ready)
print(' '.join(order))
