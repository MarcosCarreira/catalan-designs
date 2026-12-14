import os, re, sys, functools
root = sys.argv[1]; heavy = set(sys.argv[2].split(',')); starts = sys.argv[3].split(',')
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
hb = re.compile(r'set_option\s+maxHeartbeats\s+(\d+)')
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
down = {m for m in allm if (closure(m) & heavy) or m in heavy}
order, seen = [], set()
def visit(m):
    if m in seen: return
    seen.add(m)
    for d in direct(m):
        if d in down: visit(d)
    order.append(m)
for m in sorted(down): visit(m)
for m in order:
    src = open(path(m), encoding='utf-8', errors='replace').read()
    mx = max([int(x) for x in hb.findall(src)] or [0])
    print(f"{m}\t{src.count(chr(10))}\t{mx}")
