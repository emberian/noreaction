"""Isolated Chebyshev–Legendre Hamiltonian solve and longitudinal York data."""

from dataclasses import dataclass

import numpy as np
from numpy.polynomial import chebyshev as cheb, legendre as leg
from scipy.fft import dct
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import brentq

COUPLING = 80.0
SHIP = 0.055
PULSE = 0.002


def primitives(x, z, exotic, pulse):
    r2 = x * x + z * z
    a = 0.5
    if pulse:
        env = np.exp(-a * r2)
        phi, chi = SHIP * z * env, exotic * env
        px, pz = -2 * a * x * phi, SHIP * env - 2 * a * z * phi
        cx, cz = -2 * a * x * chi, -2 * a * z * chi
        p = -PULSE / (8 * np.pi * SHIP) * env * (16 * a * a * r2 - 40 * a / 3)
        q = (SHIP * z * p - PULSE / (8 * np.pi) * (8 * a / 3) * z * env) / exotic
    else:
        phi = SHIP * np.exp(-0.5 * (x * x + (z / 1.35) ** 2))
        chi = exotic * np.exp(-0.5 * ((x / 1.1) ** 2 + ((z - 1.2) / 0.85) ** 2))
        px, pz = -x * phi, -z * phi / 1.35**2
        cx, cz = -x * chi / 1.1**2, -(z - 1.2) * chi / 0.85**2
        p = q = 0 * x
    return phi, chi, px, pz, cx, cz, p, q


class SphericalPoisson:
    """Radial collocation with regular origin and vacuum multipole DtN at radius B."""

    def __init__(self, nr=93, nl=36, boundary=15.0):
        self.boundary = boundary
        t = np.cos(np.pi * np.arange(nr) / (nr - 1))
        self.r = r = boundary * (1 - t) / 2
        self.mu, weights = leg.leggauss(nl)
        self.degrees = np.arange(nl)
        self.angular = leg.legvander(self.mu, nl - 1)
        self.proj = self.angular * (weights[:, None] * (2 * self.degrees + 1) / 2)
        w = (-1.0) ** np.arange(nr)
        w[[0, -1]] *= 0.5
        diff = r[:, None] - r
        np.fill_diagonal(diff, 1)
        D = (w / w[:, None]) / diff
        np.fill_diagonal(D, 0)
        D -= np.diag(D.sum(axis=1))
        self.D = D
        self.factor = []
        op = r[:, None] ** 2 * (D @ D) + 2 * r[:, None] * D
        for l in self.degrees:
            A = op - np.eye(nr) * l * (l + 1)
            A[0] = D[0] if l == 0 else np.eye(1, nr)[0]
            A[-1] = D[-1]
            A[-1, -1] += (l + 1) / boundary
            self.factor.append(lu_factor(A))

    def solve(self, source):
        b = (source @ self.proj) * self.r[:, None] ** 2
        b[[0, -1]] = 0
        return np.column_stack([lu_solve(f, b[:, l]) for l, f in enumerate(self.factor)])

    def series(self, modes):
        a = dct(modes, type=1, axis=0) / (len(self.r) - 1)
        a[[0, -1]] *= 0.5
        return a

    def sample(self, modes, x, z):
        r = np.hypot(x, z)
        mu = np.divide(z, r, out=np.zeros_like(r), where=r > 0)
        t = np.maximum(1 - 2 * r / self.boundary, -1)
        vals = np.zeros_like(r)
        # Evaluate each radial mode before Legendre synthesis. Avoid Ngrid x Nr x Nl arrays.
        p0, p1 = np.ones_like(r), mu
        for l, coeff in enumerate(self.series(modes).T):
            u = cheb.chebval(t, coeff) if np.any(coeff) else 0.0
            u = np.where(
                r > self.boundary,
                modes[-1, l] * (self.boundary / np.maximum(r, self.boundary)) ** (l + 1),
                u,
            )
            pl = p0 if l == 0 else p1
            vals += u * pl
            if l:
                p0, p1 = p1, ((2 * l + 1) * mu * p1 - l * p0) / (l + 1)
        return vals


@dataclass
class Slice:
    solver: SphericalPoisson
    modes: np.ndarray
    exotic: float
    pulse: bool
    york: np.ndarray
    info: dict

    def state(self, x, z):
        psi = 1 + self.solver.sample(self.modes, x, z)
        phi, chi, _, _, _, _, p, q = primitives(x, z, self.exotic, self.pulse)
        r = np.hypot(x, z)
        # The exterior of this known vector solution decays exponentially.
        # A radial derivative does not have the scalar monopole's 1/r tail.
        wr = np.zeros_like(r)
        if self.pulse:
            wr = np.where(
                r <= self.solver.boundary,
                self.solver.sample(self.york, x, z),
                -2 * r * PULSE * np.exp(-r * r),
            )
        wx, wz = wr * x / np.maximum(r, 1e-300), wr * z / np.maximum(r, 1e-300)
        fac = psi**-6
        return dict(
            cf=psi**-2,
            alpha=np.ones_like(x),
            phi=phi,
            chi=chi,
            p=p * fac,
            q=q * fac,
            aDD00=-2 * wz * fac / 3,
            aDD11=-2 * wz * fac / 3,
            aDD22=4 * wz * fac / 3,
            aDD02=wx * fac,
        )


def initial_data(case, nr=93, nl=36, amplitude=None):
    if case not in {"positive", "screened", "pulse"}:
        raise ValueError(case)
    solver = SphericalPoisson(nr, nl)
    r, mu = solver.r[:, None], solver.mu
    x, z = r * np.sqrt(1 - mu**2), r * mu
    pulse = case == "pulse"
    # W has only its z component. div W = -2 z C exp(-r^2) solves
    # (4/3) Delta div W = div F. Then Delta W_z=F_z-d_z div W/3.
    york = np.zeros((nr, nl))
    york_err = 0.0
    if pulse:
        wz_modes = solver.solve(PULSE * (4 * r * r - 6) * np.exp(-r * r) * np.ones_like(z))
        york[:, 0] = solver.D @ wz_modes[:, 0]
        york_err = np.max(np.abs(york[:, 0] + 2 * PULSE * r[:, 0] * np.exp(-r[:, 0] ** 2)))
    wr = york[:, 0, None]
    A2 = 2 * (wr * np.sqrt(1 - mu**2)) ** 2 + (8 / 3) * (wr * mu) ** 2

    def solve(exotic):
        phi, chi, px, pz, cx, cz, p, q = primitives(x, z, exotic, pulse)
        grad2 = px * px + pz * pz - cx * cx - cz * cz
        V = COUPLING * phi**2 * chi**2

        def source(psi):
            return -(
                np.pi * psi * grad2
                + 2 * np.pi * psi**5 * V
                + (np.pi * (p * p - q * q) + A2 / 8) * psi**-7
            )

        psi = np.ones_like(x)
        for it in range(60):
            modes = solver.solve(source(psi))
            updated = 1 + modes @ solver.angular.T
            defect = np.max(np.abs(updated - psi))
            if defect < 5e-16:
                break
            psi = updated
        else:
            raise ArithmeticError("Hamiltonian iteration failed")
        mass = 2 * solver.boundary * modes[-1, 0]
        # Integral of -Delta psi/(2 pi); independent high-order radial quadrature.
        mono = (-source(updated) @ solver.proj)[:, 0] * solver.r**2
        integral = cheb.chebint(solver.series(mono))
        vol = solver.boundary * (cheb.chebval(1, integral) - cheb.chebval(-1, integral))

        # Independent force on the free positive scalar from its exact subsystem balance.
        # The potential stress is counted separately from both free energies.
        def volume(values):
            mono = (values @ solver.proj)[:, 0] * solver.r**2
            coeff = cheb.chebint(solver.series(mono))
            return 2 * np.pi * solver.boundary * (cheb.chebval(1, coeff) - cheb.chebval(-1, coeff))

        du_r = (solver.D @ modes) @ solver.angular.T
        du_mu = leg.legval(mu, leg.legder(modes.T, axis=0)).reshape(nr, -1)
        du_z = mu * du_r + np.divide((1 - mu**2) * du_mu, r, out=np.zeros_like(x), where=r > 0)
        force_int = volume(updated**6 * (2 * COUPLING * phi * chi**2) * pz)
        # gamma_ij,z = 4 gamma_ij (log psi)_,z; include time derivatives of both fields.
        free_trace = 1.5 * (p * updated**-6) ** 2 - 0.5 * (px**2 + pz**2) * updated**-4
        force_metric = volume(updated**6 * 2 * du_z / updated * free_trace)
        # Backward error on the perturbation u, without differentiating a constant 1.
        d2u = solver.D @ (solver.D @ modes)
        du = solver.D @ modes
        l = solver.degrees
        src = source(updated) @ solver.proj
        pieces = (r * r * d2u, 2 * r * du, -l * (l + 1) * modes, -r * r * src)
        residual = np.max(abs(sum(pieces)[1:-1]))
        info = dict(
            case=case,
            amplitude=exotic,
            M_surface=float(mass),
            M_volume=float(vol),
            fixed_point_defect=float(defect),
            scaled_radial_residual=float(residual),
            Pz_source=float(volume(-p * pz + q * cz)),
            payload_force_interaction=float(force_int),
            payload_force_geometry=float(force_metric),
            iterations=it + 1,
            nr=nr,
            nl=nl,
            york_derivative_error=float(york_err),
            psi_min=float(updated.min()),
        )
        return Slice(solver, modes, exotic, pulse, york, info)

    if amplitude is not None:
        return solve(amplitude)
    exotic = (
        brentq(lambda b: solve(b).info["M_surface"], 0.02, 0.10, xtol=4e-16)
        if case == "screened"
        else 0.036
    )
    return solve(exotic)
