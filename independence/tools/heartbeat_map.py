import os, re, sys
root = sys.argv[1]; starts = sys.argv[2:]
imp = re.compile(r'^\s*(?:public\s+|private\s+)?(?:meta\s+)?import\s+(?:all\s+)?([\w.]+)', re.M)
def path(m): return os.path.join(root, *m.split('.')) + '.lean'
seen, stack = set(), list(starts)
while stack:
    m = stack.pop()
    if m in seen or not os.path.exists(path(m)): continue
    seen.add(m)
    stack += imp.findall(open(path(m), encoding='utf-8', errors='replace').read())
hb = re.compile(r'set_option\s+maxHeartbeats\s+(\d+)\s+in\s*\n\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+)*(theorem|lemma|def|abbrev|instance|example)\s+([^\s:({\[]*)')
glob = re.compile(r'^set_option\s+maxHeartbeats\s+(\d+)\s*$', re.M)
rows = []
for m in seen:
    s = open(path(m), encoding='utf-8', errors='replace').read()
    for x in hb.finditer(s):
        rows.append((int(x.group(1)), m, x.group(3) or '(anon)', s[:x.start()].count('\n') + 1))
    for x in glob.finditer(s):
        rows.append((int(x.group(1)), m, '(file-wide)', s[:x.start()].count('\n') + 1))
rows.sort(reverse=True)
print('modules in closure:', len(seen), ' raised-heartbeat declarations:', len(rows))
for n, m, d, l in rows:
    if n >= 400000:
        print(f'{n:>9}  {m.replace("OAI.NumberTheory.Transcendence.","T.")}:{l}  {d}')
print('counts by limit:', {k: sum(1 for r in rows if r[0] == k) for k in sorted({r[0] for r in rows}, reverse=True)})
