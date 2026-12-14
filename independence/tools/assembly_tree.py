import os, re, sys
root, start = sys.argv[1], sys.argv[2]
defs = {}   # full name -> (file, body)
steps = {}  # assemblyStep full name -> file
thm = re.compile(r'^(?:theorem|instance|def|lemma)\s+([\w.]+\.assembled)\s*:(.*?)(?=^\S)', re.M | re.S)
for dp, _, fs in os.walk(os.path.join(root, 'OAI')):
    for f in fs:
        if not f.endswith('.lean'): continue
        p = os.path.join(dp, f); s = open(p, encoding='utf-8', errors='replace').read()
        mod = os.path.relpath(p, root)[:-5].replace('/', '.')
        for m in thm.finditer(s + '\nEND'): defs.setdefault(m.group(1), (mod, m.group(2)))
        for m in re.finditer(r'(?:theorem|def|lemma|abbrev|instance)\s+([\w.]*assemblyStep)\b', s):
            steps.setdefault(m.group(1), mod)
seen, order = set(), []
def visit(n):
    if n in seen: return
    seen.add(n)
    if n not in defs: order.append((n, 'NOT FOUND', [])); return
    mod, body = defs[n]
    kids = re.findall(r'@([\w.]+\.assembled)\b', body)
    order.append((n, mod, kids))
    for k in kids: visit(k)
visit(start)
short = lambda x: x.replace('OAI.NumberTheory.Transcendence.', '')
mods = {}
for n, mod, kids in order:
    print(short(n), '|', short(mod), '|', len(kids), 'args')
    mods[mod] = mods.get(mod, 0) + 1
print('\nassembled definitions per file:', {short(k): v for k, v in mods.items()})
print('total nodes', len(order))
