# Catalan designs

Marcos Costa Santos Carreira, October-December 2026.

This repository holds the paper *General designs and an irrationality exponent for Catalan's constant*
(`paper/catalan_design_extension_v3`, revised 7 November 2026; version 2, of 21 October 2026, is
`paper/catalan_design_extension_v2`, and version 1, of 9 October 2026, is `paper/catalan_design_extension`), its
companion note *Determinant constructions for the Dirichlet beta value at four* (`paper/beta4_determinants`), the
scripts and run logs behind every computed statement in them, and the verification report on the preprint they
build on. It also holds the paper *Algebraic independence of pi, log 2, Catalan's constant and Dirichlet L-values* (`independence/`,
14 December 2026 - 1 January 2027), with its Lean file and the record of the build that checked it.

Archived on Zenodo (the first DOI of each line resolves to the latest version):

- *General designs and an irrationality exponent for Catalan's constant*: doi:10.5281/zenodo.23326324 (v1: 10.5281/zenodo.23326325; v2: 10.5281/zenodo.23532239; v3: 10.5281/zenodo.24042950)
- *Determinant constructions for the Dirichlet beta value at four*: doi:10.5281/zenodo.23326646 (v1: 10.5281/zenodo.23326647)
- *Algebraic independence of pi, log 2, Catalan's constant and Dirichlet L-values*: doi:10.5281/zenodo.25212243 (v1: 10.5281/zenodo.25212244; v2: 10.5281/zenodo.25217710; v3: 10.5281/zenodo.25218074; v4: 10.5281/zenodo.25260018; v5: 10.5281/zenodo.25458715; v6: 10.5281/zenodo.25868163; version 6 also on Hexagon as hexagon:2701.00625, https://hexagonmath.org/2701.00625v1; folder `independence/`)

The preprint is OpenAI, *Catalan's constant is irrational*, 24 September 2026:
<https://github.com/openai/math/blob/main/preprints/Catalans-constant-is-irrational-September-24-2026/paper.pdf>.
It is linked here and not copied.

## Contents of the note (version 2)

1. Four conditions on the five design parameters under which the argument of the preprint proves that
   Catalan's constant G is irrational (Theorem 6, with a proof that follows the preprint section by section).
2. The design (96, 15, 6, 8, 5), which satisfies the four conditions with a certified gap of 2.59e-3, about
   twenty times the gap of the preprint's design (Section 4, Theorem 17), and the design (36, 6, 2, 3, 2),
   proposed by H. S. Bojnal in issue #1 of this repository, with a certified gap of 2.53e-3 (Section 5,
   Theorem 23).
3. An upper bound for the irrationality exponent of G (Section 6): the ingredients of R. K. Jha
   (doi:10.5281/zenodo.23237269), checked for a general design, with the minors of size m < n bounded by an
   energy estimate for m nodes from the certificate of condition (C4), with sharper bounds for the row and
   column determinants (Schur polynomials; Section 6.5), with the degree bound of S. Litsey
   (github.com/slitsey/catalan-irrationality-measure), and with nonvanishing at prime scales p whose square
   does not divide the denominator (Lemma 29), give mu(G) < 2 294 for (36, 6, 2, 3, 2) and mu(G) < 2 426 for
   (96, 15, 6, 8, 5) (Theorem 41). For the design of the preprint, Jha obtains 10^8 and Litsey 8 127.
   Measurements of the determinants near G indicate that the method gives about 1.85e3 (Observation 43), and
   locate the remaining loss in the treatment of the row and column determinants outside the energy and in the
   bound for the entries (Section 6.7, Conjecture 49).
4. The best constant the real-place estimate can certify for a given design, written as an equilibrium
   problem for two measures (Section 7), with numerical values for the preprint's design and (96, 15, 6, 8, 5).
5. Appendix D: the preprint of Z.-W. Sun (arXiv:2609.04176) also states that Catalan's constant is irrational;
   D. Wachs (arXiv:2609.22339) shows that its final estimate does not follow from its derivation, and Appendix D
   confirms this by an exact computation for B = 20, ..., 100, so the note does not rely on that preprint.

Changes from version 1: Lemma 29 (nonvanishing when p^2 does not divide b, in place of p not dividing b),
which replaces n0 by n0/2 in the exponent; Section 5 (the design (36, 6, 2, 3, 2), with its certificates in
Appendices A and B); Observation 19 (design search with the exponent as objective); Theorem 41 (previously
Theorem 35, mu(G) < 2 715) now gives 2 294. The numbering after Section 4 has shifted by one section.

## Changes in version 3 (7 November 2026)

A new Section 7. S. Litsey (github.com/slitsey/catalan-irrationality-measure, commit 65cfcc2) proved mu(G) <= 295. In his proof every
column replaced by a prescribed point carries a binomial factor from an entrywise bound of a generalized
Vandermonde determinant. The paper replaces it by a bound from the dual Cauchy identity that depends on the free
points and enters the energy method as the column field alpha log(1 + tau s), tau = 73/100. The trial sequences of
the energy method and the reference measures of Litsey's bound for the row determinant are re-fitted to this field
and depend on the fraction alpha of prescribed columns (convex combinations of finitely many fitted ones); his
alternative on near-extremal configurations is checked with the new trial; the column weight with Davis' nodes is
certified, sup <= 56.21. Result: mu(G) <= 280.59 (Theorem 50). The proof is computer-assisted (exact rational and
interval arithmetic for the first and the large case, double precision with explicit error budgets for the column
weight and the row-determinant caps) and not formalized; its scripts are in `exponent281/` (see
`exponent281/README.md`) and its certification is described in Appendix E. Sections 1-6 and their numbering are
unchanged apart from the introduction, the abstract and a short added paragraph at the start of Section 6; the
equilibrium section is now Section 8. A standalone draft of Section 7, written on the same day, is kept in
`archive/`.

## Contents of the companion note on beta(4)

Attempts to carry the method to beta(4) = 1 - 1/3^4 + 1/5^4 - ...: logarithmic kernels with the measure of the
preprint, a second measure with rational moments, very-well-poised forms of Rivoal and Zudilin, determinants of
half-integer arrays, a weighted arcsine measure whose determinants have entries in Q + Q beta(4) (with proofs),
Hankel determinants of very-well-poised forms, a scan of hypergeometric recurrences, and determinants with poles
at the negative squares, as in A. Fauzan's proof that zeta(5) is irrational (Section 11), whose analogue for
beta(4) is measured. None comes close to a proof. For the half-integer determinants and the weighted measure the
two bounds are measured (up to n = 40 and n = 32): the gap between them stays several times the gap of the same
construction for G, and the excess comes from the denominators of weight four. These are observations, labelled
as such in the note. Appendix A records our checks of the proofs of A. Fauzan (zeta(5)) and L. Lai (1, zeta(3),
zeta(4)), with no error found.

## Contents of the paper on algebraic independence (14 December 2026)

*Algebraic independence of pi, log 2 and Catalan's constant* (`independence/paper/`) deduces two results from
theorems of OpenAI's release of 12 December 2026 (<https://github.com/openai/math>: five preprints and a Lean
formalization).

1. The irrationality exponent of G is 2 (Theorem 1). G is the imaginary part of the dilogarithm at i, an iterated
   integral on the projective line minus 0, 1 and infinity, so it lies in the field of iterated integrals on
   curves of the release, whose irrational real elements have irrationality exponent 2.
2. pi, log 2 and G are algebraically independent over the algebraic numbers, and so are pi, log 2, G and zeta(3)
   (Theorem 2). In particular G is transcendental and G/pi^2 is irrational.

Both results are formalized in Lean (`independence/lean/CatalanExponent.lean`) and were checked inside the
release, with the axioms propext, Classical.choice and Quot.sound only; `independence/README.md` describes the
build, the one change made to the release, and the record of the run. Two of the release theorems used in the
paper have no published proof in prose. The Lean proof of Theorem 1 shows that G lies in the field of iterated
integrals through a third release theorem, also without a prose proof, in place of the explicit integral of the
paper. Version 2 of the paper (`independence/paper/catalan_G_independence_v2_20261214`) states this, and opens its
abstract with the dependence on the released theorems; version 3 (`independence/paper/catalan_G_independence_v3_20261214`)
cites the similar papers and proofs found when publishing. The mathematics is unchanged. Version 4
(`independence/paper/catalan_G_independence_v4_20261215`, 15 December 2026) adds a proof in prose that G is
transcendental over the field of periods of 1-motives, assuming three results of the released preprints; Proposition 4.13 of version 4 gives a second proof of the independence of pi, log 2 and G that
does not use the release theorem on Dirichlet L-values and assumes instead two of these results (Theorems A and B of the paper). The note
above bounds mu(G) from above with explicit constants; the paper's theorem mu(G) = 2 (Theorem 1.3 in version 4) gives the exact value by a different method,
without an explicit constant. Version 5 (`independence/paper/catalan_G_independence_v5_20261220`, 20 December 2026)
assumes two results of the released preprints, the period orbit bound and the Mumford-Tate conjecture for abelian
varieties (Theorems A and B of version 5); the comparison of realizations assumed in version 4 is proved from a
theorem of Ayoub and the work of Cisinski and Deglise, so the independence of pi, log 2 and G (Corollary 1.2 of
version 5) assumes only the period orbit bound. Version 6 (`independence/paper/catalan_G_independence_v6_20261231`, published
1 January 2027) extends the method to all non-critical primitive Dirichlet L-values: they are algebraically independent
over the periods of 1-motives under Theorems A and B (Theorem 1.3, which contains the theorem on G), and, under Theorem A
alone, over the algebraic numbers together with pi and the logarithms of cyclotomic units (Theorem 1.4; Corollary 1.5
gives pi, log 2, G and zeta(3)) and over pi and the logarithms of all algebraic numbers (Corollary 8.5). It also
corrects the proof of Lemma 4.7 (weight-two nonvanishing for the motive of paths from -1 to i), for which version 5
cited Goncharov's ICM 1994 survey; the new proof uses a nonsplit two-dimensional subquotient.

## Layout

| Folder | Content |
|---|---|
| `paper/` | `catalan_design_extension_v3.tex` and `.pdf` (current); `catalan_design_extension_v2.tex` and `.pdf` (version 2); `catalan_design_extension.tex` and `.pdf` (version 1); `beta4_determinants.tex` and `.pdf` (companion note) |
| `new_design/` | scripts for Sections 4, 5 and 8 (Section 7 in version 2), with the logs and outputs of the runs cited in Appendix C; `runs/<design>/` holds the outputs for designs other than (96, 15, 6, 8, 5) |
| `exponent/` | the measurements of Section 6 (`measure_scout.py` with its logs; `structure_scouts/` for Section 6.7; see `exponent/README.md`) |
| `beta4/` | the measurement scripts of the companion note with their logs and the helper modules they import; `scouts/` holds its exploration scripts (see `beta4/README.md`) |
| `sun/` | the check of Appendix D (`sun_catalan_check.py` with its log); `scouts/` holds the exploration scripts |
| `verification/` | the verification report on the preprint and its four scripts (see `verification/README.md`) |
| `exponent281/` | certification for Section 7 (exponent 280.59): scripts, trial data, reference pairs, results and logs (see `exponent281/README.md`) |
| `archive/` | `catalan_exponent281.tex` and `.pdf`, a standalone draft of Section 7 (7 November 2026) |
| `independence/` | the paper on the algebraic independence of pi, log 2, G and Dirichlet L-values (14 December 2026 - 1 January 2027), the Lean file and the build record of its machine-checked results (see `independence/README.md`) |

## Scripts of the note

All scripts are Python 3, take no arguments (except the scouts), state their pass criteria in the
docstring, print progress lines, and end with `GATE_FAILS = <number of failed criteria>`. Each writes
`<name>_out.json` and `<name>_log_<date>_<time>.txt` next to itself (the certification scripts of
Sections 4 and 5 write them to `new_design/runs/<design>/` for any design other than (96, 15, 6, 8, 5); they
read the design from `new_design/design_config.py`, or from the environment variable `CAT_DESIGN` set by
`run_design_cert.py`). Every run listed below ended with
`GATE_FAILS = 0` on the author's computer. Requirements: `mpmath`, `numpy`, `scipy`; `fz5_check.py`, `b4_fauzan.py` and the scouts `fz_*_scout.py`, `cmp_content.py` also need `python-flint`.

| Script | Statement in the note | Run time of the logged run |
|---|---|---|
| `new_design/cat_newdesign_check.py` | structural conditions, ranks modulo 131, valuations (Section 4) | 5 min |
| `new_design/cat_design_search.py` | design search (Section 4.5, Observation 18) | 4 min |
| `new_design/cat_mu_search.py` | design search with the exponent as objective (Observation 19) | 12 min |
| `new_design/run_design_cert.py` | runs `cat_cert4_new.py`, `cat_newdesign_check.py`, `cat_tail_opt.py`, `cat_tail_edges.py`, `cat_cert7_new.py` for (36, 6, 2, 3, 2), (88, 14, 5, 7, 5), (52, 8, 3, 4, 3) (Section 5, Observation 19, Theorem 41) | 5 min |
| `new_design/cat_cert4_new.py` | condition (C3): pivots modulo 131, Appendix A | 6 s |
| `new_design/cat_tail_opt.py` | coefficients of the 46-coefficient certificate (Remark 16) | 3 s |
| `new_design/cat_tail_edges.py` | coefficients of Proposition 15 (Appendix B) | 4 s |
| `new_design/cat_cert7_new.py` | condition (C4): certificate for both coefficient files | 24 s |
| `exponent/measure_scout.py` | Observation 43 (radius on which the determinants stay small) | 12 min to 90 min per size set |
| `exponent/structure_scouts/inv_probe.py` | Observation 46, n = 96, 120, 144 (smallest singular value; no pass criteria) | 7 min |
| `new_design/cat_equilibrium.py` | equilibrium problem (Section 7) | 42 s |
| `beta4/b4_balance.py` | companion note, Observation 8, Table 1 | 5 min |
| `beta4/b4_denominators.py` | companion note, Observation 9 (needs `b4_balance.py` in the same folder) | 30 s |
| `beta4/b4_route3.py` | companion note, Observations 17, 18 and 20 (weighted measure, denominators by prime, Hankel determinants) | 2.5 min |
| `beta4/b4_cmf_scan.py` | companion note, Section 10 (hypergeometric recurrences, very-well-poised pairs) | 17 min |
| `beta4/b4_cmf_filter.py` | companion note, Observation 23 (limits of the recurrences; needs the output of `b4_cmf_scan.py`) | 4 min |
| `beta4/fz5_check.py` | companion note, Observation 26 (Fauzan's determinants for zeta(5), n = 1, 2, 3; positive control) | 5 min |
| `beta4/b4_fauzan.py` | companion note, Observations 27-29 (determinants with poles at the negative squares; common scale) | 25 s |
| `beta4/fz5_padic_check.py` | checks of Fauzan's local bounds (3.12) and Proposition 4.3 on the exact determinants, n = 1, 2, 3 (companion note, Section 11) | 6 min |
| `beta4/audit_fauzan_lai.py` | checks of the constants and lemmas of Fauzan and Lai listed in the companion note, Appendix A (runs the scripts in `beta4/fauzan_audit/` and `beta4/lai_audit/`) | 45 s |
| `sun/sun_catalan_check.py` | Appendix D (Proposition 3.1 of Sun at B = 20; Observation in Appendix D) | 20 s |

`cat_cert7_new.py` certifies the coefficient files `cat_tail_opt_out.json` and `cat_tail_edges_out.json`
committed here (and, for (36, 6, 2, 3, 2), those in `new_design/runs/36_6_2_3_2/`); the SHA-256 values of
the edge-tail files are printed in the note. Running `cat_tail_opt.py` or
`cat_tail_edges.py` again overwrites these files, and with other versions of `numpy` or `scipy` the
optimiser may return different coefficients. To check the certificate of the note, run `cat_cert7_new.py`
on the committed files.

## Licence

Code: MIT (`LICENSE`). The note, the report and the paper on algebraic independence (`paper/`,
`verification/verification_report.*`, `independence/paper/`):
Creative Commons Attribution 4.0 International (`LICENSE-paper.md`).

## Acknowledgement

The note, the scripts and this repository were prepared with the assistance of Claude (Anthropic).
All production runs were made by the author on his own computer, except the Lean build in `independence/`,
which the author ran on a rented cloud machine.
