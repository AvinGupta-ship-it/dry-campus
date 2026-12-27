"""ctypes binding of the compiled kernel."""

from __future__ import annotations

import ctypes as ct
import importlib.util

import numpy as np

_D, _I32, _I64 = ct.c_double, ct.c_int32, ct.c_int64
_PD, _PF, _PU8 = ct.POINTER(_D), ct.POINTER(ct.c_float), ct.POINTER(ct.c_uint8)
_PI32, _PI64 = ct.POINTER(_I32), ct.POINTER(_I64)


class Config(ct.Structure):
    """Mirror of ``vl_config`` in ``csrc/kernel.h``."""

    _fields_ = [
        ("nx", _I32),
        ("ny", _I32),
        ("nz", _I32),
        ("dx", _D),
        ("dy", _D),
        ("z_face", _PD),
        ("z0", _D),
        ("gbeta", _D),
        ("u_target", _PD),
        ("force_x", _D),
        ("fringe_start", _I32),
        ("fringe_rate", _D),
        ("inflow", _PF * 3),
        ("inflow_speed", _D),
        ("inflow_drift", _D),
        ("nudge_rate", _D),
        ("smagorinsky", _D),
        ("closure", _I32),
        ("limiter", _I32),
        ("prandtl_t", _D),
        ("courant", _D),
        ("dt_max", _D),
        ("n_scalars", _I32),
        ("surface_flux", _D),
        ("strat", _PD),
        ("sponge_base", _D),
        ("sponge_rate", _D),
        ("cell_type", _PU8),
        ("w_unit", _PF),
        ("n_source", _I64),
        ("source_index", _PI64),
        ("source_rate", _PF),
        ("n_probe", _I64),
        ("probe_index", _PI64),
        ("n_group", _I32),
        ("probe_group", _PI32),
        ("t_spin", _D),
        ("t_average", _D),
        ("t_series", _D),
        ("budget_column", _I32),
        ("wall_limit", _D),
    ]


class Result(ct.Structure):
    """Mirror of ``vl_result`` in ``csrc/kernel.h``."""

    _fields_ = [
        ("u", _PF),
        ("v", _PF),
        ("w", _PF),
        ("s0", _PF),
        ("s1", _PF),
        ("probe_mean", _PD),
        ("series", _PD),
        ("series_capacity", _I64),
        ("series_count", _I64),
        ("mean_s0", _PD),
        ("mean_u", _PD),
        ("mean_w", _PD),
        ("mean_s1", _PD),
        ("profile", _PD),
        ("heat_flux", _D),
        ("storage_rate", _D),
        ("sponge_heat", _D),
        ("averaged_time", _D),
        ("dt_mean", _D),
        ("max_divergence", _D),
        ("solid_leak", _D),
        ("wall_seconds", _D),
        ("limited_fraction", _D),
        ("steps", _I64),
        ("status", _I32),
    ]


def pointer(array: np.ndarray | None, ctype):
    """Pointer to a contiguous array, or a null pointer."""
    if array is None:
        return None
    if not array.flags.c_contiguous:
        raise ValueError("kernel arrays must be C-contiguous")
    return array.ctypes.data_as(ct.POINTER(ctype))


def load():
    """Return the compiled ``vl_run`` function."""
    spec = importlib.util.find_spec("ventles._kernel")
    if spec is None or spec.origin is None:
        raise ImportError("the compiled ventles kernel was not found; reinstall the package")
    function = ct.CDLL(spec.origin).vl_run
    function.argtypes = [ct.POINTER(Config), ct.POINTER(Result)]
    function.restype = ct.c_int
    return function
