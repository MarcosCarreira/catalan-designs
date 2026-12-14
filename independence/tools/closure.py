import os, re, sys
root = sys.argv[1]; start = sys.argv[2]
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
def path(mod): return os.path.join(root, *mod.split('.')) + '.lean'
seen, stack, missing = set(), [start], set()
while stack:
    m = stack.pop()
    if m in seen: continue
    seen.add(m)
    p = path(m)
    if not os.path.exists(p): missing.add(m); continue
    src = open(p, encoding='utf-8', errors='replace').read()
    for d in imp.findall(src):
        if d.split('.')[0] in ('Mathlib', 'Lean', 'Std', 'Init', 'Batteries', 'Aesop', 'Qq', 'ProofWidgets', 'Plausible', 'LeanSearchClient', 'ImportGraph'): continue
        stack.append(d)
local = sorted(m for m in seen if m not in missing)
print('modules in closure (local):', len(local)); print('unresolved non-Mathlib imports:', sorted(missing)[:20])
pat = {k: re.compile(v) for k, v in dict(sorry=r'\bsorry\b', admit=r'\badmit\b', axiom=r'^\s*(?:private\s+|protected\s+)?axiom\s', native=r'native_decide|Lean\.ofReduceBool|ofReduceBool', implemented=r'@\[implemented_by|@\[extern', opaque=r'^\s*opaque\s', unsafe=r'\bunsafe\b').items()}
tot_lines = 0; hits = {k: [] for k in pat}
for m in local:
    src = open(path(m), encoding='utf-8', errors='replace').read(); tot_lines += src.count('\n')
    nocomment = re.sub(r'/-.*?-/', '', src, flags=re.S); nocomment = re.sub(r'--[^\n]*', '', nocomment)
    for k, r in pat.items():
        for mm in r.finditer(nocomment): hits[k].append(m)
print('lines:', tot_lines)
for k, v in hits.items(): print(f'{k}: {len(v)} hits in {len(set(v))} modules', sorted(set(v))[:5])
top = {}
for m in local:
    key = '.'.join(m.split('.')[:4]); top[key] = top.get(key, 0) + 1
print('by area:', sorted(top.items(), key=lambda t: -t[1])[:15])
