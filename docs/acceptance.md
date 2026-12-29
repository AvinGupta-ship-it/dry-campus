# Acceptance criteria: status

The criteria are defined in section 20 of `RESEARCH_MANUAL.md`. They were fixed before the main simulations and were not changed. "Not met" is a result and is reported in the manuscript.

| ID | Status | Evidence |
|---|---|---|
| AC-01, AC-02 | met | `sources/SOURCE_REGISTRY.csv`, `sources/CYRUSONE_CONTEXT.csv`, checked by `analysis/validate_records.py` |
| AC-03, AC-04 | met | `packages/drywake/tests/test_plant.py`, `test_campus_limits.py` |
| AC-05 | met | units in field names of all public interfaces |
| AC-06 | met | `packages/drywake/tests/test_theory.py`, `feasibility/theory_checks.py` |
| AC-07 | met | `strict=True` raises `DomainError`; plant curves always do |
| AC-08 | met | largest departure 1.5 percent in 269 runs |
| AC-09 | met | orders 1.87 to 1.99 for momentum and 1.91 for temperature |
| AC-10 | not met | the index stays below 10 percent for the mean in two of three conditions. In the third the observed order is low and the index is 67 percent, while the change from the production grid to the finest is 13 percent |
| AC-11 | not met in 14 runs | sampling error above 3 percent, up to 8 percent, in 14 array runs, most of them with a rise below 3 K |
| AC-12 | not met | mean dimensionless shear 7 percent high; 23 percent high at the lowest point of the range |
| AC-13 | not met | OpenFOAM gives 0.49 to 0.75 times the rise of `ventles`, depending on grid and momentum scheme. Pitch series: 9 percent between 4.5 and 2.25 m strips |
| AC-14 | not met for one station | complete years: Phoenix 19, Springfield 19, Waco 17 |
| AC-15 | met | `results/climate_summary.json` |
| AC-16 | met | `results/record_check.json` |
| AC-17 | met | about 3,800 effective samples; the chain is longer than 50 autocorrelation times |
| AC-18 | met | Supplement, posterior table. Capture, side supply, lane alignment and the roof factor are not identified |
| AC-19 | met | commit `5e2f4838e9` fixes the model and precedes the first comparison with held-out runs |
| AC-20 | met | `training()` in `analysis/calibration.py` selects training runs only |
| AC-21 | met | paired cases share heat, airflow and wind by construction in `analysis/campaigns.py` |
| AC-22 | not met | three terms (discharge momentum, fetch, wind mixing) raise the held-out error by at least 5 percent when removed; the others matter on the training runs only |
| AC-23 | met | unit test, 1e-10 |
| AC-24 | met | `analysis/e21_consolidation.py` evaluates every point of its grid |
| AC-25 | met | separation is favored at every point with a 90 percent interval above zero |
| AC-26 | shortfall reported | the scaling leaves 3 percent of the variance unexplained in the base series and 12 percent over all yard runs |
| AC-27 | not met | the two-thirds and one-third laws are not confirmed; the paper does not call any relation a law of its own |
| AC-28 to AC-30 | met | manuscript, representative campuses and limits |
| AC-31, AC-32 | met | `results/record_check.json` |
| AC-33 | met | dependencies in `workflow/Snakefile` |
| AC-34 | partly met | share within a factor of two 0.71 (limit 0.7); geometric bias 1.38 (limit 1.30); worst ratio inside the bracket. Claims restricted as planned |
| AC-35 | not met | condenser: right order of directions, share within a factor of two 0.44 |
| AC-36 | met | stated as comparison between simulations |
| AC-37 | reported for three of five traverses | the simulations cover the traverses at sites with published capacity |
| AC-38 | met | the sampled range of rated efficiency includes all six selections |
| AC-39 | met | manuscript Table 1 and `docs/validation_report.md` |
| AC-40 | not met | coverage 42 percent; later results use the held-out error |
| AC-41 | met | largest half-width 0.047 |
| AC-42 | met for the exponent and the losses | second subgrid model and finer grid for the exponent; halved rises for the losses |
| AC-43 | met | `results/hypotheses.json` |
| AC-44 | met | clean-environment installation and full test suites on Linux (x86-64) and macOS (arm64) with Python 3.11 and 3.13, `.github/workflows/ci.yml` |
| AC-45 | met | test suites of both packages |
| AC-46 | met | full workflow run from archived simulations |
| AC-47 | met | the check mode writes to `results/check` only |
| AC-48 | met | `docs/run_examples.py`, a step of the continuous integration on Linux and macOS |
| AC-49 | met | `analysis/paper_numbers.py` writes every number of the text |
| AC-50 | met | identifiers of all references resolved against bibliographic services |
| AC-51 | met | manuscript, supplement and reports compile without errors |
| AC-52 | met | Supplement, hypotheses table |
| AC-53, AC-54 | met | `paper/report.tex`, `paper/summary.tex` |
| AC-55 | met | release archives installed and tested in a clean environment |
| AC-56 | met | `.zenodo.json` and `CITATION.cff` parse; version 1.0.0 is deposited as doi:10.5281/zenodo.25741034, all versions as doi:10.5281/zenodo.25741033 |
| AC-57 | met | `THIRD_PARTY.md` |
| AC-58, AC-59 | met | about 40 core-hours, below 1 GB of memory, no proprietary software or data |
