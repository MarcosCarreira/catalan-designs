# independence: algebraic independence of pi, log 2, Catalan's constant and Dirichlet L-values

Files for the paper *Algebraic independence of pi, log 2, Catalan's constant and Dirichlet L-values*
(`independence/paper/catalan_G_independence_v6_20261231.pdf`, version 6, dated 31 December 2026 and published on
1 January 2027; version 5, of 20 December 2026, is `independence/paper/catalan_G_independence_v5_20261220.pdf`;
version 4, of 15 December
2026, is `independence/paper/catalan_G_independence_v4_20261215.pdf`, and versions 3, 2 and 1,
of 14 December 2026, are `independence/paper/catalan_G_independence_v3_20261214.pdf`,
`independence/paper/catalan_G_independence_v2_20261214.pdf` and `independence/paper/catalan_G_independence_20261214.pdf`),
archived on Zenodo:
doi:10.5281/zenodo.25212243 (all versions; v1: 10.5281/zenodo.25212244; v2: 10.5281/zenodo.25217710; v3: 10.5281/zenodo.25218074; v4: 10.5281/zenodo.25260018; v5: 10.5281/zenodo.25458715; v6: 10.5281/zenodo.25868163). Version 6 is also on Hexagon, posted 1 January 2027 as hexagon:2701.00625 (https://hexagonmath.org/2701.00625v1). Version 2 changes the wording of the
abstract and the description of the Lean proof of the irrationality exponent. Version 3 adds the similar papers and
proofs we found when publishing (Lean developments and preprints that derive the transcendence of G or the
independence of pi, log 2 and G from the same release, and a conditional proof close to Section 6), earlier work
on G, and the count of the release's preprints. In both, the mathematics and the Lean file are unchanged. Version 4
is restructured around a proof in prose that G is transcendental over the field of periods of 1-motives (the case
of the release theorem on Dirichlet L-values that the Lean proof uses), assuming three results of the released
preprints: the period orbit bound, the construction of motives of paths, checked over number fields, and the
Mumford-Tate conjecture for 1-motives. The results deduced from the release's formal theorems (mu(G) = 2 and the
independence of pi, log 2, G and zeta(3)) are stated with their hypotheses; Appendix B describes the Lean proof of
the theorem on Dirichlet L-values. The Lean file is unchanged. Version 5 assumes two results of the released
preprints, the period orbit bound and the Mumford-Tate conjecture for abelian varieties (in version 4, for
1-motives; the passage to 1-motives now uses published theorems of Bogomolov and Jossen). The comparison of the
2-adic realization of mixed Tate motives with their Betti realization, assumed in version 4, is proved from a
theorem of Ayoub and the work of Cisinski and Deglise (Proposition 3.9). The independence of pi, log 2 and G
(Corollary 1.2) now assumes only the period orbit bound. Version 5 also proves, under the same assumption, that G
is transcendental over pi and the logarithms of all algebraic numbers (Section 7, with Pohlmann's theorem in place
of the Mumford-Tate conjecture), gives a complete proof of the suspension step (Appendix C), and records, after
Theorems A and B, which parts of the cited preprints we read. The Lean file is unchanged. Version 6 extends the
method to all non-critical primitive Dirichlet L-values (new Section 7): algebraic independence over the periods of
1-motives under Theorems A and B (Theorem 1.3), and under Theorem A alone over the algebraic numbers with pi and the
logarithms of cyclotomic units (Theorem 1.4, Corollary 1.5) and over pi and the logarithms of all algebraic numbers
(Corollary 8.5). It also corrects the proof of Lemma 4.7 (weight-two nonvanishing for the motive of paths from -1 to
i), for which version 5 cited Goncharov's ICM 1994 survey; the new proof uses a nonsplit two-dimensional subquotient.
The Lean file is unchanged.

The paper deduces two results from theorems of OpenAI's release of 12 December 2026
(<https://github.com/openai/math>), and the deductions were checked inside the Lean formalization of that release:

- the irrationality exponent of G is 2 (`catalan_irrationality_exponent`);
- pi, log 2 and G are algebraically independent over the algebraic numbers
  (`pi_log2_G_algebraicIndependent`), and so are pi, log 2, G and zeta(3)
  (`pi_log2_G_zeta3_algebraicIndependent`).

The final Lean statements use only Mathlib notions and our definition of G by its series. Their proofs depend on
theorems of the release. Two of them have no prose proof in the release's preprints: `irrationality_exponent`
(irrational real numbers in the field of iterated integrals on curves have irrationality exponent 2), which has a
challenge file, and `MixedTate.DirichletOverOne.assembled` (algebraic independence of a family of Dirichlet
L-values over the field of periods of 1-motives), which has none. The Lean proof that G lies in that field of iterated integrals uses a third release theorem,
`MixedTate.DirichletCurve.assemblyStep` (the Dirichlet L-values of the family lie in that field), in place of the
explicit integral of Proposition 8 of the paper, which is not formalized; we found no prose proof of it either.
Section 6 of the paper gives a second proof of
the independence of pi, log 2 and G that does not use the second and assumes instead two hypotheses stated there.
See Sections 3-5 and Appendix A of the paper and `docs/MATH_LEAN_MAP.md`.

## Result of the check (14 December 2026)

Lean 4.34.1 with the dependencies pinned by the release (Mathlib d13f23b), on an AWS r7g.8xlarge
(32 vCPU, 247 GB, Ubuntu 24.04, arm64):

| Theorem | Axioms reported by `#print axioms` |
|---|---|
| `catalan_irrationality_exponent` | propext, Classical.choice, Quot.sound |
| `pi_log2_G_algebraicIndependent` (and `_default`, restated with Mathlib's default instances) | propext, Classical.choice, Quot.sound |
| `pi_log2_G_zeta3_algebraicIndependent` | propext, Classical.choice, Quot.sound |
| `G_hasSum` (the series defining G converges absolutely to G) | propext, Classical.choice, Quot.sound |

`leanchecker` (the kernel replay shipped with the toolchain) accepted `CatalanExponent`,
`Deep.Absolute.PPOmegaAction` (modified) and `Deep.Absolute.PPProjective`. `leanchecker --fresh CatalanExponent`,
which also replays every imported module from scratch on one core, was started and stopped at its limit of
120 minutes without a result (exit 124; see `results/RESULT.txt`).

Each `leanchecker` line in `results/RESULT.txt` carries the warning "fixed-point-theorems: repository … has local
changes". That dependency is pinned at Lean 4.32.0; the release's `lakefile.lean` adapts it, and its other
dependencies, to Lean 4.34.1 with the patches in its `patches/` folder (here `fixed-point-theorems-lean4341.patch`).
We checked on the build machine that the package on disk is exactly the pinned commit with that patch applied
(`git apply -R --check` succeeds). We made no change to any dependency.

## Change to the release

The build used the release unchanged except `lean/OAI/NumberTheory/Transcendence/Deep/Absolute/PPOmegaAction.lean`,
from which three lemmas are removed: `trunc_preserves`, `rg_toTrunc_cut`, `snTruncate_zero`. No other declaration
of the release refers to them (a build that succeeds without them confirms this). The first and the third raise
the heartbeat limit to 4,000,000; their checks did not fit in 247 GB. The change is `lean/PPOmegaAction.diff`.
OpenAI's `lean/` folder is licensed under the Apache License 2.0; the diff is a modification of that file.

## Layout

| Path | Content |
|---|---|
| `paper/` | `catalan_G_independence_v5_20261220.tex` and `.pdf` (version 5, current); `catalan_G_independence_v4_20261215.tex` and `.pdf` (version 4); `catalan_G_independence_v3_20261214.tex` and `.pdf` (version 3); `catalan_G_independence_v2_20261214.tex` and `.pdf` (version 2); `catalan_G_independence_20261214.tex` and `.pdf` (version 1) |
| `lean/CatalanExponent.lean` | our Lean file (compiled inside the release's `lean/` folder) |
| `lean/PPOmegaAction.diff` | the change to the release |
| `scripts/cloud_check.sh` | first setup on a fresh Ubuntu 24.04 server: packages, Lean installer, the release's `lean/` folder, `lake update`, Mathlib cache |
| `scripts/theorem1_build.sh` | staged build of the 4758 release modules the file imports, compilation of our file, axioms, leanchecker; writes RESULT.txt and powers the machine off |
| `tools/` | analysis of the release sources: import closure, modules with raised heartbeat limits, dependency order, assembly tree of `DirichletOverOne.assembled` |
| `test_fakes/` | fake `lake`, `leanchecker` and `shutdown` used to test `theorem1_build.sh` before running it |
| `results/` | `RESULT.txt` and the log of the run of 14 December 2026 |
| `docs/MATH_LEAN_MAP.md` | statement-by-statement map between the paper and the Lean file |
| `docs/THEOREM1_BUILD_PLAN.md` | the build plan, the risk map of the release modules and the memory rule of thumb |

## Reproducing the check

1. A Linux machine with at least 128 GB of memory (the largest module, `Deep.Absolute.PPProjective`, peaks at
   about 115 GB) and about 60 GB of disk; the run took about 3 hours on 32 cores.
2. Put the release archive (`math-main.zip` from <https://github.com/openai/math>) and `lean/CatalanExponent.lean`
   in `/root`, then run `scripts/cloud_check.sh` as root; it unpacks the release, fetches the dependencies and the
   Mathlib cache. Stop it after the Mathlib cache step (its build stage is superseded by the next script).
3. Run `scripts/theorem1_build.sh` as root (inside `tmux`). It checks the hashes of the release files it patches
   and of our file, applies the change above, builds in stages, and writes `/home/ubuntu/RESULT.txt`.

Hashes: `CatalanExponent.lean` md5 c208a7f6af443d01b7db12e560ea3951; release archive sha256 begins
988d73ba7e5de1ec; `PPOmegaAction.lean` (release) md5 ccd66d1011aadcc8703622149382cf57.
