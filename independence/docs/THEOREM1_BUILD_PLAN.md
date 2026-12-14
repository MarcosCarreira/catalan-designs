# Formal check of Theorem 1: build plan and risk map (14 Dec 2026)

Marcos Costa Santos Carreira. Prepared with AI assistance (Claude). Script: theorem1_build.sh (supersedes ppomega_bisect.sh,
which was a diagnostic runner). Companion: MATH_LEAN_MAP.md. Ledger: notes/catalan_irrationality_20261006.md.

## What is known

- CatalanExponent.lean imports 12 release modules; their closure has 4758 release modules.
- 39 declarations in the closure raise maxHeartbeats (450 000 to 4 000 000). Raised limits mark where the release authors met
  expensive elaboration or kernel checks; they are the build's risk points.
- Measured on the r7g.8xlarge (247 GB): MixedLog 17.6 min / 37.7 GB, Katz.Fiber 13.9 min / 52.9 GB (both as released);
  PPOmegaAction without three unused lemmas 1.3 min / 3.6 GB; PPProjective still running at 8 min / 38 GB, climbing.
- openView_snJ (PPProjective): the elaborator accepts the proof; the kernel's check of the proof term is what costs
  (diagnostics: Functor.obj unfolded 36 167 times, Functor.map 18 328, CommRingCat.Hom.hom' 17 364, colimit constructions
  about 7 300). The kernel ignores reducibility attributes, so attribute changes and the rewritten proof do not help.
  The release allows 1 200 000 heartbeats there, so its authors compiled it unchanged.

## Risk map

| Class | Modules | Evidence | Plan |
|---|---|---|---|
| A: measured, fit | MixedLog, Katz.Fiber; PPOmegaAction (patched) | AWS 14 Dec | step 3 (lake skips what is built) |
| B: raised limit, not downstream of the four Mac failures | 25 modules (Cobar.Relative, Frob.Model, Lisse.EtFieldPath, ..., LoopD.Scales 4M/2M, AJGeomEtale 1.6M, Frob.Relay) | compiled on the Mac with 32 GB on 13 Dec | step 1: one at a time, so several of them never run at once |
| C: never compiled, heavy | PPProjective (openView_snJ 1.2M), UnitComparison (witness_unit 1.0M), Frob.RelayEval (Supplies.ticket 1.2M), Relative.Reflect (ticket 1.2M) | PPProjective climbing at 38 GB; the other three call PP.ticket or similar constructions | step 3: alone, 150 min each, up to 235 GB per process |
| D: never compiled, default limits | 15 modules downstream (Comparison, ComparisonProof, Single, AssemblyProof, Relative.Assembly, MixedAssembly, Katz.Center/GAGA/Conclusion, MumfordTate.G.*, GeometricPeriodFields, CommonPeriodFields) | none | step 3, in dependency order |
| E: everything else | about 4700 modules | most built on the Mac or on AWS already | step 2 (bulk) |

## Memory rule of thumb (from the 14 Dec run)

Every heavy module grows at about the same rate, 4-6 GB per minute: Lean checks one declaration at a time on one core
and keeps its unfolding caches until that declaration is finished (memory drops between declarations). Memory is
therefore about 6 GB times the minutes spent on the most expensive declaration, and the heartbeat limit bounds that
time: at most about 100 GB per million heartbeats (PPProjective 1.2M -> 114.7 GB; Katz.Fiber 0.8M -> 52.9 GB;
MixedLog 0.85M -> 37.7 GB; PPOmegaAction's two unused 4M lemmas -> up to about 400 GB, which is why they could not
fit in 247 GB). The limit is a ceiling only: LoopD.Scales allows 4M and compiled in 32 GB.

## Steps (theorem1_build.sh)

0. Preflight, about 3 min: G_summable/G_hasSum in a Mathlib-only file (must compile, else stop); the instance check at Mathlib
   level; leanchecker found and run on that file (if absent, the kernel recheck is skipped and RESULT says so).
1. The 25 class-B modules, one `lake build` each, in dependency order.
2. Bulk build of the 11 imports that are not downstream.
3. The 22 downstream modules, one `lake build` each, in dependency order (classes A, C, D).
4. CatalanExponent.lean to an olean; axioms; leanchecker on our file and the two Deep.Absolute modules; leanchecker --fresh
   on our file.

The run stops at the first failed or timed-out step, writes RESULT.txt (one line per step: result, minutes, peak GB and the
largest module) and powers off. Rerunning resumes: lake skips what is built.

## Tested here (Mac VM, fake lake and fake Lean processes, 14 Dec)

Success path; failure in step 3 (stops, RESULT, power-off); preflight failure (stops before any build); watchdog sampling and
kill above the cap; leanchecker absent; refusal when another Lean process is running. Not testable here: real lake and Lean
behaviour (module naming with -R, leanchecker's command line); the preflight checks those on a small file in the first minutes.

## If step 3 fails at PPProjective (or another class-C module)

The RESULT gives its peak memory and minutes. Options then: a larger machine for that one module (r7g.16xlarge, 512 GB, needs
a vCPU quota increase to 64), or a proof of openView_snJ whose kernel check is cheaper (interactive work in VS Code on the
server, or Aristotle with the statement fixed).
