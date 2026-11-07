"""Litsey's 295 version (commit 65cfcc2), design (58,9,3,5,3): certification of our first and large cases (no arguments, 1 worker).

What it does
  36 tasks (certfields295.TASKS): the X, Y, residual and near fields of our large-case anchors
  51/500, 3/10, 1 and the X, Y fields of our first-case anchors 1/10, 1/5, 3/10, 9/20, 7/10, 1, all at
  tau = 73/100 (anchors295.json).  Each field is covered by Taylor-model cells (fieldcert.py: exact
  rational polynomial shifts, mpmath interval logarithms); target = floating-point maximum + 1e-6, raised
  if the cover finds a larger value (logged).  A task stops after 400000 cells.
  Then certify_check295.py checks the slope requirements, the alternative of his Sec. 7 and prints rho'
  and the exponent.  Run first: certify_w58.py, ri_refit.py, ri_cert7.py (the check reads their results).
Output: progress lines on screen and in certify_all295.log; results in certify_results295.json.
  Restartable: finished tasks are skipped.
Expected duration: about 1 hour with 1 worker.
Expected results (dry run, fake_results295.py): slope requirements first 3.7477, large 3.8078;
  near (Sec. 7) about 3.89 (certified by ri_cert7.py); with W = 56.21 rho' about 281.8, exponent about 281.
  The last line must read  GATE_FAILS = 0.
"""
import sys, os, site, time, json
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), site.getusersitepackages()]
from multiprocessing import Pool
WORKERS = 1
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, 'certify_all295.log'); RES = os.path.join(HERE, 'certify_results295.json')

def say(*a):
    s = time.strftime('%H:%M:%S ') + ' '.join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, 'a') as fh: fh.write(s + '\n')

def run_task(nm):
    os.chdir(HERE)
    import certfields295 as CF, fieldcert as FC
    t0 = time.time()
    f, dom, splits, T, info = CF.task(nm)
    say('start %-10s target %.9f' % (nm, float(T)))
    total = 0; fails = []; worst = None
    for lo, hi in dom:
        def lg(n, a, b, u, st, msg=''): say('  %-10s %6d cells, at [%.6g, %.6g] upper %.9f, stack %d %s' % (nm, n, a, b, u, st, msg))
        ok, n, w, fl, T = FC.cover(f, lo, hi, T, splits=splits, log=lg, auto=CF.SLACK)
        total += n; fails += fl; worst = w if worst is None else min(worst, w)
    import mpmath
    out = dict(task=nm, target=str(T), ok=(not fails) and bool(mpmath.isfinite(T)), cells=total, minslack=str(worst), seconds=time.time() - t0,
               fails=[[str(x) for x in fl_] for fl_ in fails[:5]])
    say('done  %-10s ok=%s cells=%d %.0fs  certified cap %.9f' % (nm, out['ok'], total, out['seconds'], float(T)))
    return out

if __name__ == '__main__':
    os.chdir(HERE)
    import certfields295 as CF
    done = json.load(open(RES)) if os.path.exists(RES) else {}
    todo = [t for t in CF.TASKS if not (t in done and done[t]['ok'])]
    say('certify_all: %d tasks, %d to run, %d workers' % (len(CF.TASKS), len(todo), WORKERS))
    with Pool(WORKERS) as pool:
        for out in pool.imap_unordered(run_task, todo):
            done[out['task']] = out
            json.dump(done, open(RES, 'w'), indent=1)
    import certify_check295
    certify_check295.main()
