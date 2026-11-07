# exponent281: certification for Section 7 of *General designs and an irrationality exponent for Catalan's constant*

Scripts, trial data, fitted reference pairs, result files and run logs for Section 7 and Appendix E of
`paper/catalan_design_extension_v3.pdf` (version 3, 7 November 2026).

The scripts read S. Litsey's repository as text from its zip archive at commit
65cfcc216b2fd8a6c52f84a8ea41fb654b11eddb, which is not copied here. Download
<https://github.com/slitsey/catalan-irrationality-measure/archive/65cfcc216b2fd8a6c52f84a8ea41fb654b11eddb.zip>
and put it in this folder (any name `catalan-irrationality-measure-*.zip`), or set the environment variable
`LITSEY_ZIP` to its path. Requirements: Python 3.10 or later, `numpy`, `mpmath`, `scipy`; `cvxpy` (with the
Clarabel solver) only for the fits. All scripts use one core.

## Certification (run in this order; none takes arguments)

| Script | Statement in the paper | Run time of the logged run |
|---|---|---|
| `certify_w58.py` | column weight with Davis' nodes, sup_y (w(y) + 58 (1-y) log(100/73)) <= 56.21 (Proposition 54) | 30 s |
| `ri_refit.py` | the 13 reference pairs of the row-determinant case (Section 7.6); writes `ri_refit_t0.73_g4.json` | 15 min |
| `certify_all295.py` | covers of the 36 fields of the first and the large case (Proposition 57, Table 4); ends with `certify_check295.py` | 12 min |
| `ri_cert7.py` | caps and intercepts at the 13 reference pairs and the slope of the row-determinant case (Proposition 59, Table 5) | 69 min |
| `certify_check295.py` | slopes of the three cases, Litsey's alternative with our trial (Proposition 60), Litsey's condition PayW' (Section 7.7); gates G0-G6 | 1 min |

The last line of `certify_check295.py` must read `GATE_FAILS = 0`; it prints `mu(G) <= 280.59`.

## Fits (produce the data files; arguments as in the logged runs)

| Script | Output |
|---|---|
| `opt_mid.py 0.73 0.102,0.3,1` | `mid_a0.1020_z0.73.json`, `mid_a0.3000_z0.73.json`, `mid_a1.0000_z0.73.json` (large case) |
| `opt_first_mid.py 0.73 0.1,0.2,0.3,0.45,0.7,1` | `fmid_a*_z0.73.json` (first case) |
| `anchors_export.py` | collects both into `anchors295_rebuilt.json` and compares with `anchors295.json` (differences at the 1e-17 level from the platform's floating point; the certified data is `anchors295.json`) |
| `ri_refit.py` | `ri_refit_t0.73_g4.json` (see above) |

## Modules

`fieldcert.py` (cover engine: Taylor models on dyadic cells, exact rational polynomial shifts, `mpmath` interval
arithmetic), `newfields.py` (rounding to 2^-60, closed forms, norms), `certfields295.py` (the 36 fields and
targets), `fake_results295.py` (dry run with the floating-point maxima as caps), `ri_data.py`, `ri_fields.py`
(Litsey's Route I data and fields in floating point), `ri_energy.py` (pair energies for the fits),
`ri_energy_cert.py` (enclosures of the pair energies), `ri_cert.py` (certified bounds of the Route I row and
column fields: Taylor bounds with explicit second-derivative bounds, quasi-convex bounds for near cells, explicit
error budgets in double precision), `litsrc.py`, `litdata.py`, `qpbase.py`.

## Logs and results of the runs cited in the paper

`certify_w58.log`, `certify_w58_results.json`; `ri_refit.log`, `ri_refit_t0.73_g4.json`; `certify_all295.log`,
`certify_results295.json`; `ri_cert7.log`, `ri_cert7_results.json` (7 November 2026, on the author's machine);
`certify_check295.log` (package test in a clean copy of this folder, 47 s, `GATE_FAILS = 0`).
