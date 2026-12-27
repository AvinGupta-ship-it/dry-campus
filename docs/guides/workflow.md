# Experiment workflow

The workflow runs from the repository root with Snakemake.

```
pip install snakemake matplotlib pyarrow SALib scikit-learn
snakemake -s workflow/Snakefile -c1 --config mode=check   # unit tests and short verification cases
snakemake -s workflow/Snakefile -c2 paper                 # everything, from archived simulation summaries
```

Simulation summaries are part of the archive. Remove `results/les` to repeat the simulations, which takes about 15 core hours, or
remove one summary to repeat one case.

Three inputs are not redistributed: the hourly weather files (`analysis/fetch_climate.py` downloads them and checks their hashes), and
the two reports from which benchmark figures were digitized. Place the reports in `data/raw/literature` as `hgsys.pdf` (OSTI 491393)
and `ucdavis_acc.pdf` (UC Davis report to EPRI, 2009) to repeat the digitization. The digitized values are included.

The cross-code comparison needs OpenFOAM v2412 and is run by hand with the scripts in `validation/openfoam`.
