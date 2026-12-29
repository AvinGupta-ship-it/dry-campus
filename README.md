# dry-campus

How much does a data center that rejects its heat to air warm the air it breathes, and what does that cost?

This repository holds a theory of the effect, a large-eddy simulation code (`ventles`), a fast predictive model (`drywake`), all
simulation summaries, the analysis, and the manuscript.

Paper: [What a dry-cooled data center campus breathes: thermal self-interference in heat rejection to air](https://avingupta-ship-it.github.io/dry-campus/)

```
packages/ventles     simulation of heat-rejection arrays in the wind (C and Python)
packages/drywake     intake rise, downwind warming, usable IT power, chiller-free limits (Python)
analysis             one script per experiment
workflow/Snakefile   the whole chain from raw data to manuscript
results              simulation summaries and experiment results with manifests
data                 digitized benchmarks and processed weather records
validation/openfoam  the same flow in a second code
docs                 theory, guides, data dictionary, validation report
paper                manuscript, supplement, reports for practitioners
RESEARCH_MANUAL.md   questions, hypotheses, methods and acceptance criteria
```

## Install

```
sudo apt install libfftw3-dev            # or: conda install -c conda-forge fftw
pip install ./packages/drywake[calibration] ./packages/ventles
```

## First result

```
$ drywake rise --length 63 --width 63 --heat-mw 60 --wind 5
$ drywake worst-wind --length 63 --width 63 --heat-mw 60
```

[`docs/guides/quick_start.md`](docs/guides/quick_start.md) continues from here.

## Reproduce

```
snakemake -s workflow/Snakefile -c1                          # figures, tables and manuscript from archived simulations
snakemake -s workflow/Snakefile -c1 check --config mode=check  # unit tests and short verification cases
```

The archive contains the statistics of every simulation, so no simulation has to be repeated. Removing a file from `results/les`
makes the workflow run that case again. The raw weather files (255 MB) are fetched from NOAA on first use.

## Scope

The work uses public information only. It is independent of CyrusOne and of every other operator, and no operator has reviewed
or endorsed it. Layouts are synthetic. Results for representative campuses do not describe the equipment, layout or performance
of any facility. The models support concept studies and do not replace site-specific analysis or review by a qualified engineer.

## License and citation

BSD-3-Clause; see `LICENSE` and `THIRD_PARTY.md`. Citation metadata are in `CITATION.cff`.

Gupta, A. (2026). *Thermal self-interference of dry-cooled data center campuses: simulations, reduced-order model and analysis*.
Zenodo. [doi:10.5281/zenodo.25741033](https://doi.org/10.5281/zenodo.25741033) (all versions), [doi:10.5281/zenodo.25741034](https://doi.org/10.5281/zenodo.25741034) (version 1.0.0)
