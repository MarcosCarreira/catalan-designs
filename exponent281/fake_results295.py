"""Dry run: certify_results295.json with the floating-point targets as caps (NOT a certificate)."""
import json, certfields295 as CF
R = {}
for t in CF.TASKS:
    f, dom, sp, T, info = CF.task(t); R[t] = dict(task=t, target=str(T), ok=True)
json.dump(R, open('fake_results295.json', 'w'), indent=1)
