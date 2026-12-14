import os, re, sys, functools
root = sys.argv[1]; heavy = set(sys.argv[2].split(',')); starts = sys.argv[3].split(',')
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
hb = re.compile(r'set_option\s+maxHeartbeats\s+(\d+)')
decl = re.compile(r'^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+)*(theorem|lemma|def|abbrev|instance|example)\s+([^\s:({\[]*)', re.M)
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
rows = []
for m in allm:
    s = open(path(m), encoding='utf-8', errors='replace').read()
    for x in hb.finditer(s):
        n = int(x.group(1)); d = decl.search(s, x.end())
        name = d.group(2) if d else '?'
        down = bool(closure(m) & heavy) or m in heavy
        rows.append((n, m, s[:x.start()].count('\n') + 1, name, down))
rows.sort(key=lambda r: -r[0])
print('closure', len(allm), 'raised limits', len(rows), ' >= 400000:', sum(r[0] >= 400000 for r in rows))
for n, m, l, name, down in rows:
    if n >= 400000:
        print(f"{n:>8} {'DOWN' if down else '    '} {m.replace('OAI.NumberTheory.Transcendence.','T.')}:{l} {name}")
