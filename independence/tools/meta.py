import os, re, sys
sys.path.insert(0, os.path.expanduser('~/tools'))
root = sys.argv[1]; start = sys.argv[2]
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
P = lambda m: os.path.join(root, *m.split('.')) + '.lean'
seen, st = set(), [start]
while st:
    m = st.pop()
    if m in seen or not os.path.exists(P(m)): continue
    seen.add(m)
    for d in imp.findall(open(P(m), encoding='utf-8', errors='replace').read()):
        if d.startswith('OAI') or d.startswith('ComparatorChallenges'): st.append(d)
pat = re.compile(r'^\s*(elab|macro|syntax|macro_rules|elab_rules|run_cmd|run_elab|initialize)\b|addDecl|Environment\.|@\[csimp\]|set_option\s+debug|Kernel', re.M)
h = {}
for m in seen:
    s = open(P(m), encoding='utf-8', errors='replace').read()
    s = re.sub(r'/-.*?-/', '', s, flags=re.S); s = re.sub(r'--[^\n]*', '', s)
    for x in pat.finditer(s): h.setdefault(x.group(0).strip()[:30], set()).add(m)
for k, v in h.items(): print(k, len(v), sorted(v)[:3])
print('modules', len(seen))
