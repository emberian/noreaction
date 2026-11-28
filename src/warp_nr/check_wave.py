"""Test the outgoing Weyl projection against a polarized Einstein–Rosen wave."""

import ctypes
from math import pi

import numpy as np
from scipy.special import j0, j1


def check(build):
    fields, diags = [v.split() for v in (build / "layout.txt").read_text().splitlines()]
    lib = ctypes.CDLL(str((build / "warp.so").resolve()))
    arr = np.ctypeslib.ndpointer(dtype=np.float64, ndim=3, flags="C_CONTIGUOUS")
    lib.evaluate.argtypes = [
        arr,
        arr,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_int,
    ]
    lib.evaluate.restype = None
    h, nr, nz = 0.025, 160, 16
    # Odd axial cell count puts a cell on z=0. The C kernel accepts any axial size.
    nz += 1
    x = h * (np.arange(nr) + 0.5)
    u = np.zeros((len(fields), nz, nr + 3))
    m = np.zeros((len(diags), nz, nr + 3))
    state = dict(zip(fields, u[:, :, 3:]))
    amp = 1e-6
    for t in (0.0, pi / 2):
        wave = amp * j0(x) * np.cos(t)
        ut = -amp * j0(x) * np.sin(t)
        state["cf"][:] = np.exp(wave / 3)
        state["alpha"][:] = np.exp(-wave)
        K = ut * np.exp(wave)
        state["trK"][:] = K
        for key, sign in [("00", 1), ("11", 1), ("22", -1)]:
            bar = np.exp((2 / 3 - 2 * sign) * wave)
            state["hDD" + key][:] = bar - 1
            state["aDD" + key][:] = bar * (sign - 1 / 3) * K
        lib.evaluate(u, m, nr, nz, h, 0.0, 1, 1)
        actual = m[diags.index("weyl"), nz // 2, 3:]
        # U=amp J0(x) cos(t), at the equator Psi4=-U_tt+U_x/(2x)+U_tx.
        exact = amp * ((j0(x) - j1(x) / (2 * x)) * np.cos(t) + j1(x) * np.sin(t))
        error = np.max(np.abs(actual[8:-5] - exact[8:-5])) / amp
        print(f"Einstein–Rosen t={t:.5g} max |Psi4-Psi4_linear|/amplitude = {error:.4g}")
        if error > 2e-5:
            raise ArithmeticError("Electric/magnetic outgoing Weyl check failed")
