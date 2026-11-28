"""Second time derivative of the proper-energy centroid on a time-symmetric slice."""

import numpy as np
from numpy.polynomial.legendre import leggauss

from .initial import COUPLING, primitives


def acceleration(data, step=0.002):
    if data.pulse:
        raise ValueError("This identity requires time symmetry")
    radii, wr = leggauss(64)
    mu, wm = leggauss(48)
    B = data.solver.boundary
    r = B * (1 + radii[:, None]) / 2
    z, x = r * mu, r * np.sqrt(1 - mu**2)

    def perturb(dx, dz):
        return data.solver.sample(data.modes, x + dx, z + dz)

    u = perturb(0, 0)
    psi = 1 + u
    h = step
    xp, xm, zp, zm = (perturb(a, b) for a, b in [(h, 0), (-h, 0), (0, h), (0, -h)])
    ux, uz = (xp - xm) / (2 * h), (zp - zm) / (2 * h)
    uxx, uzz = (xp + xm - 2 * u) / h**2, (zp + zm - 2 * u) / h**2
    uxz = (perturb(h, h) - perturb(h, -h) - perturb(-h, h) + perturb(-h, -h)) / (4 * h * h)
    lap_u = uxx + ux / x + uzz
    phi, chi, px, pz, cx, cz, _, _ = primitives(x, z, data.exotic, False)
    grad2 = px**2 + pz**2
    dot = ux * px + uz * pz
    rho = 0.5 * grad2 / psi**4
    vol = np.pi * B * r * r * wr[:, None] * wm * psi**6
    energy = np.sum(vol * rho)
    center = np.sum(vol * rho * z) / energy
    V = COUPLING * phi**2 * chi**2
    Vphi = 2 * COUPLING * phi * chi**2
    lap_flat = phi * (x**2 - 2 + z**2 / 1.35**4 - 1 / 1.35**2)
    pdot = (lap_flat + 2 * dot / psi) / psi**4 - Vphi
    # Ric_ij phi_,i phi_,j with both contractions Euclidean here.
    hessian = uxx * px**2 + 2 * uxz * px * pz + uzz * pz**2
    ric = -2 * (hessian + grad2 * lap_u) / psi + (6 * dot**2 - 2 * grad2 * (ux**2 + uz**2)) / psi**2
    kdot = (ric - 8 * np.pi * (grad2**2 - (px * cx + pz * cz) ** 2 + psi**4 * V * grad2)) / psi**8
    redistribution = (z - center) * (-pdot * Vphi + kdot + 8 * np.pi * V * rho)
    transport = -pdot * pz / psi**4
    return dict(
        z0=float(center),
        acceleration=float(np.sum(vol * (redistribution + transport)) / energy),
        transport=float(np.sum(vol * transport) / energy),
        redistribution=float(np.sum(vol * redistribution) / energy),
    )
