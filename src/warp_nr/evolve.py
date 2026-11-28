"""RK4 driver and coordinate-sphere extraction for the generated meridian kernels."""

import csv
import ctypes
import json
from math import ceil, factorial, pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import lpmv

from .initial import COUPLING, initial_data
from .worldtube import flux as ll_flux


class Sphere:
    """Six-point interpolation with axis parity, Gauss–Legendre polar quadrature."""

    def __init__(self, radius, h, nz, ntheta=64):
        mu, w = leggauss(ntheta)
        self.r, self.mu, self.weights = radius, mu, 2 * pi * w
        self.basis = {
            l: np.sqrt((2 * l + 1) * factorial(l - 2) / (4 * pi * factorial(l + 2))) * lpmv(2, l, mu)
            for l in range(2, 9)
        }

        def stencil(v):
            ix = np.floor(v).astype(int)[:, None] + np.arange(-2, 4)
            wt = np.ones_like(ix, dtype=float)
            for k in range(6):
                for j in range(6):
                    if j != k:
                        wt[:, k] *= (v - ix[:, j]) / (k - j)
            deriv = np.zeros_like(wt)
            for k in range(6):
                for j in range(6):
                    if k == j:
                        continue
                    term = np.ones(len(v)) / (h * (k - j))
                    for m in range(6):
                        if m not in (j, k):
                            term *= (v - ix[:, m]) / (k - m)
                    deriv[:, k] += term
            return ix, wt, deriv

        i, wi, di = stencil(radius * np.sqrt(1 - mu**2) / h - 0.5)
        j, wj, dj = stencil(radius * mu / h + (nz - 1) / 2)
        self.i = np.where(i < 0, -1 - i, i)[:, None, :]
        self.j = j[:, :, None]
        self.w = wj[:, :, None] * wi[:, None, :]
        self.interp = [self.w, wj[:, :, None] * di[:, None, :], dj[:, :, None] * wi[:, None, :]]
        self.parity = np.where(i < 0, -1, 1)[:, None, :]
        self.ll_prev = np.zeros(2)
        self.ll_out = np.zeros(2)
        self.news = np.zeros_like(mu)
        self.previous = np.zeros_like(mu)
        self.integrals = np.zeros(4)
        self.flux = np.zeros(4)

    def sample(self, field):
        # All surface observables sampled here are even under x -> -x.
        return (field[self.j, self.i] * self.w).sum(axis=(1, 2))

    def extract(self, d, state, dt, shock):
        def surface(k):
            return self.r**2 * np.dot(self.weights, self.sample(d[k]))

        psi = self.sample(d["weyl"])
        self.news += 0.5 * dt * (self.previous + psi)
        self.previous = psi
        waves = self.r**2 * self.weights * self.news**2 / (16 * pi)
        matter_e, matter_p, grav_e, grav_p = ll_flux(self, state, COUPLING, shock)
        flux = np.array([matter_e, matter_p, waves.sum(), waves @ self.mu])
        self.integrals += 0.5 * dt * (self.flux + flux)
        self.flux = flux
        row = dict(
            radius=self.r,
            E_LL=surface("llE"),
            P_LL=surface("llP"),
            dipole_LL=surface("llD"),
            wave_lapse=np.max(np.abs(self.sample(state["alpha"]) - 1)),
        )
        for l, Y in self.basis.items():
            row[f"psi{l}0"] = (self.weights * Y) @ psi
        n2, n3 = [(self.weights * self.basis[l]) @ self.news for l in (2, 3)]
        row["gw_Pdot23"] = 2 * self.r**2 * n2 * n3 / np.sqrt(7) / (16 * pi)
        row.update(zip(("mat_Edot", "mat_Pdot", "gw_Edot", "gw_Pdot"), flux))
        row.update(zip(("mat_Eout", "mat_Pout", "gw_Eout", "gw_Pout"), self.integrals))
        ll = np.array([grav_e, grav_p])
        self.ll_out += 0.5 * dt * (ll + self.ll_prev)
        self.ll_prev = ll
        for key, v, out in zip(("ll_grav_E", "ll_grav_P"), ll, self.ll_out):
            row[key + "dot"] = v
            row[key + "out"] = out
        return row


def run(args):
    h = args.length / args.nr
    nr, nz = args.nr, 2 * args.nr
    if (
        nr < 12
        or args.length <= 0
        or args.cadence <= 0
        or args.end <= 0
        or not all(0 < r < args.length - 6 * h for r in args.radii)
    ):
        raise ValueError("Require positive scales and extraction stencils inside the grid")
    intervals = ceil(args.end / args.cadence)
    sample_dt = args.end / intervals
    steps = ceil(sample_dt / (0.23 * h))
    dt = sample_dt / steps
    build = args.build_dir
    fields, diagnostics = [line.split() for line in (build / "layout.txt").read_text().splitlines()]
    lib = ctypes.CDLL(str((build / "warp.so").resolve()))
    arr = np.ctypeslib.ndpointer(dtype=np.float64, ndim=3, flags="C_CONTIGUOUS")
    integer, real = ctypes.c_int, ctypes.c_double
    lib.evaluate.argtypes = [arr, arr, integer, integer, real, real, integer, integer]
    lib.advance.argtypes = [arr] * 4 + [integer, integer, real, real, real, integer, integer]
    lib.evaluate.restype = lib.advance.restype = None
    u = np.zeros((len(fields), nz, nr + 3))
    stage, k, acc = (np.zeros_like(u) for _ in range(3))
    md = np.zeros((len(diagnostics), nz, nr + 3))
    state = dict(zip(fields, u[:, :, 3:]))
    d = dict(zip(diagnostics, md[:, :, 3:]))
    x, z = np.meshgrid((np.arange(nr) + 0.5) * h, (np.arange(nz) + 0.5 - nz / 2) * h)
    r2 = x * x + z * z
    data = initial_data(args.case)
    for key, value in data.state(x, z).items():
        state[key][:] = value
    meta = dict(
        **data.info,
        nr_evol=nr,
        nz=nz,
        length=args.length,
        h=h,
        dt=dt,
        end=args.end,
        cadence=sample_dt,
        gauge=args.gauge,
        radii=args.radii,
        coupling=COUPLING,
    )
    args.output.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
    spheres = [Sphere(r, h, nz) for r in args.radii]
    shock = int(args.gauge == "shock")
    writer = None
    with args.output.open("w") as f:
        for index in range(intervals + 1):
            if index:
                lib.advance(u, stage, k, acc, nr, nz, h, dt, COUPLING, shock, steps)
            lib.evaluate(u, md, nr, nz, h, COUPLING, shock, 1)
            if not np.isfinite(md).all() or state["alpha"].min() <= 0 or state["cf"].min() <= 0:
                raise FloatingPointError(f"Unphysical grid at t={index*sample_dt}")
            weight = 2 * pi * h * h * x * d["dv"]
            pos, neg = weight * d["epos"], weight * d["eneg"]
            epos, eneg = pos.sum(), neg.sum()
            zp, zm = (pos * z).sum() / epos, (neg * z).sum() / eneg
            # Upper bound on frozen-coefficient coordinate speeds (Euclidean directions).
            a, c = 1 + state["hDD00"], 1 + state["hDD22"]
            eig = np.minimum(1 + state["hDD11"], 0.5 * (a + c - np.hypot(a - c, 2 * state["hDD02"])))
            alpha, cf = state["alpha"], state["cf"]
            gauge_speed = np.sqrt(alpha**2 + 1 if shock else 2 * alpha) * cf
            speeds = np.hypot(state["vetU0"], state["vetU2"]) + np.maximum.reduce(
                [gauge_speed, alpha * cf, np.ones_like(cf)]
            ) / np.sqrt(eig)
            core = r2 < 9
            row = dict(
                t=index * sample_dt,
                z_plus=zp,
                z_minus=zm,
                E_plus=epos,
                E_minus_abs=eneg,
                E_int=(weight * d["inter"]).sum(),
                width_plus=np.sqrt((pos * (x * x + (z - zp) ** 2)).sum() / epos),
                core_plus=pos[core].sum() / epos,
                core_minus=neg[core].sum() / eneg,
                beta_z_min=state["vetU2"].min(),
                beta_z_max=state["vetU2"].max(),
                theta_ahead=-np.interp(zp + 1, z[:, 0], state["trK"][:, 0]),
                theta_behind=-np.interp(zp - 1, z[:, 0], state["trK"][:, 0]),
                speed_max=speeds.max(),
            )
            for sphere in spheres:
                inside = r2 < sphere.r**2
                vol = weight[inside]
                vals = dict(
                    row,
                    H_rms=np.sqrt(np.average(d["H"][inside] ** 2, weights=vol)),
                    M_rms=np.sqrt(
                        np.average((d["Mx"][inside] ** 2 + d["Mz"][inside] ** 2), weights=vol)
                    ),
                    matter_Pz=(weight[inside] * d["jz"][inside]).sum(),
                    matter_dipole=(
                        vol * z[inside] * (d["epos"] - d["eneg"] + d["inter"])[inside]
                    ).sum(),
                )
                vals.update(sphere.extract(d, state, sample_dt if index else 0.0, shock))
                if writer is None:
                    writer = csv.DictWriter(f, fieldnames=vals)
                    writer.writeheader()
                writer.writerow(vals)
            f.flush()
