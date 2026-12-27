# Quick start

```
git clone https://github.com/AvinGupta-ship-it/dry-campus && cd dry-campus
python -m venv .venv && . .venv/bin/activate
pip install ./packages/drywake            # pure Python
sudo apt install libfftw3-dev             # or: brew install fftw, conda install fftw
pip install ./packages/ventles            # compiles a small C kernel
```

Predict the intake rise of a 60 MW yard in a 5 m/s wind:

```
drywake rise --length 63 --width 63 --heat-mw 60 --wind 5
```

Check the solver on three canonical flows (about ten minutes on one core):

```
ventles verify
```

Simulate a small array. This case is a check of the installation. Its grid is too coarse for conclusions.

```toml
# small.toml
name = "small"
wind_m_s = 5.0
spin_s = 60.0
average_s = 60.0

[grid]
length_m = 160.0
width_m = 80.0
height_m = 60.0
dx_m = 2.5
dz_m = 1.5
z_uniform_m = 12.0

[[arrays]]
x_m = 50.0
y_m = 40.0
length_m = 20.0
width_m = 20.0
heat_density_w_m2 = 15000.0
strip_m = 5.0
lane_m = 5.0
```

```
ventles run small.toml --out results
```
