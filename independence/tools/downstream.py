import os, re, sys, functools
root = sys.argv[1]
heavy = sys.argv[2].split(','); mods = sys.argv[3].split(',')
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
def path(m): return os.path.join(root, *m.split('.')) + '.lean'
@functools.lru_cache(None)
def deps(m):
    p = path(m)
    if not os.path.exists(p): return frozenset()
    out = set()
    for d in imp.findall(open(p, encoding='utf-8', errors='replace').read()):
        if os.path.exists(path(d)): out.add(d); out |= deps(d)
    return frozenset(out)
import sys as _s; _s.setrecursionlimit(100000)
for m in mods:
    d = deps(m); hit = [h.split('.')[-1] for h in heavy if h in d]
    print(f"{m.replace('OAI.NumberTheory.Transcendence.','T.'):45s} imports heavy: {', '.join(hit) if hit else '-'}")
