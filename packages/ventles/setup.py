"""Builds the C kernel as a shared library inside the package."""

import os
import platform

from setuptools import Extension, setup

portable = os.environ.get("VENTLES_PORTABLE", "0") == "1"
native = ["-march=native"] + (["-mprefer-vector-width=512"] if platform.machine() == "x86_64" else [])
flags = ["-O3", "-ffast-math", "-std=gnu11"] + ([] if portable else native)
sources = ["kernel.c", "momentum.c", "scalar.c", "pressure.c", "sgs.c", "module.c"]

setup(
    ext_modules=[
        Extension(
            "ventles._kernel",
            sources=[f"csrc/{name}" for name in sources],
            depends=["csrc/kernel.h"],
            include_dirs=["csrc"],
            libraries=["fftw3f", "m"],
            extra_compile_args=flags,
        )
    ]
)
