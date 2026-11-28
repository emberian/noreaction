"""Finite-radius Landau–Lifshitz flux, evaluated independently of curvature extraction.

H^{a i b j}= -eps^{a i k l} eps^{b j m n} g_km g_ln / 2.
In (partial_i partial_j H - 2 |g| G) all second metric derivatives
cancel identically. Evaluate both terms on the affine jet of the physical
four-metric. This gives precisely 16 pi |g| t_LL in arbitrary coordinates.
"""

from itertools import permutations
from math import pi

import numpy as np

# Axisymmetric indices still span all four spacetime directions.
eps = np.zeros((4,) * 4)
for inds in permutations(range(4)):
    eps[inds] = (-1) ** sum(a > b for i, a in enumerate(inds) for b in inds[i + 1 :])


def contract(spec, *arrays):
    return np.einsum(spec, *arrays, optimize=True)


def flux(sphere, state, coupling, shock):
    """Return surface integrals of |g| (T^{ai}, t_LL^{ai}) in the asymptotic chart."""

    def sample(name):
        odd = name.endswith(("U0", "DD02"))
        grid = state[name][sphere.j, sphere.i] * (sphere.parity if odd else 1)
        return [np.sum(grid * weights, axis=(1, 2)) for weights in sphere.interp]

    n = len(sphere.mu)

    def zeros(*dims):
        return np.zeros((n, *dims))

    alpha, ax, az = sample("alpha")
    cf, wx, wz = sample("cf")
    K = sample("trK")[0]
    h = zeros(3, 3)
    a = zeros(3, 3)
    dh = zeros(3, 3, 3)
    for i, j in [(0, 0), (1, 1), (2, 2), (0, 2)]:
        h[:, i, j], dh[:, 0, i, j], dh[:, 2, i, j] = sample(f"hDD{i}{j}")
        a[:, i, j] = sample(f"aDD{i}{j}")[0]
        if i != j:
            h[:, j, i], a[:, j, i] = h[:, i, j], a[:, i, j]
            dh[:, :, j, i] = dh[:, :, i, j]
    h += np.eye(3)
    b, B, db = zeros(3), zeros(3), zeros(3, 3)
    for i in (0, 2):
        b[:, i], db[:, 0, i], db[:, 2, i] = sample(f"vetU{i}")
        B[:, i] = sample(f"betU{i}")[0]
    rot = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 0]])
    x = sphere.r * np.sqrt(1 - sphere.mu**2)
    dh[:, 1] = (rot @ h - h @ rot) / x[:, None, None]
    db[:, 1] = (b @ rot.T) / x[:, None]
    metric = h / cf[:, None, None] ** 2
    da = np.stack([ax, np.zeros(n), az], axis=1)
    dw = np.stack([wx, np.zeros(n), wz], axis=1)
    dg3 = (dh - 2 * h[:, None] * dw[:, :, None, None] / cf[:, None, None, None]) / cf[
        :, None, None, None
    ] ** 2
    da0 = (b * da).sum(axis=1) - (alpha**2 + 1 if shock else 2 * alpha) * K
    db0 = contract("nk,nki->ni", b, db) + 0.75 * B
    lie = db @ metric
    dg0 = contract("nk,nkij->nij", b, dg3) + lie + lie.transpose(0, 2, 1)
    dg0 -= 2 * alpha[:, None, None] * (a + h * K[:, None, None] / 3) / cf[:, None, None] ** 2
    dgamma = np.concatenate([dg0[:, None], dg3], axis=1)
    dalpha = np.column_stack([da0, da])
    dbeta = np.concatenate([db0[:, None], db], axis=1)
    g = zeros(4, 4)
    g[:, 1:, 1:] = metric
    g[:, 0, 1:] = g[:, 1:, 0] = contract("nij,nj->ni", metric, b)
    g[:, 0, 0] = -(alpha**2) + (b * g[:, 0, 1:]).sum(axis=1)
    dg = zeros(4, 4, 4)
    dg[:, :, 1:, 1:] = dgamma
    cross = contract("nkij,nj->nki", dgamma, b) + dbeta @ metric
    dg[:, :, 0, 1:] = dg[:, :, 1:, 0] = cross
    dg[:, :, 0, 0] = (
        -2 * alpha[:, None] * dalpha
        + contract("ni,nki->nk", b, cross)
        + contract("ni,nki->nk", g[:, 0, 1:], dbeta)
    )
    inv, det = np.linalg.inv(g), -np.linalg.det(g)
    # Lower Christoffel C_(a b c). R_ab = g^kl g^mn(C_mal C_nkb - C_mab C_nkl).
    ch = 0.5 * (dg.transpose(0, 2, 1, 3) + dg.transpose(0, 2, 3, 1) - dg)
    ric = contract("nkl,nmp,nmal,npkb->nab", inv, inv, ch, ch) - contract(
        "nkl,nmp,nmab,npkl->nab", inv, inv, ch, ch
    )
    Gup = inv @ ric @ inv - 0.5 * inv * contract("nab,nab->n", inv, ric)[:, None, None]
    ddH = -contract("aikl,bjmo,nikm,njlo->nab", eps, eps, dg, dg)
    grav = ddH / (16 * pi) - det[:, None, None] * Gup / (8 * pi)
    T = zeros(4, 4)
    fields = []
    for name, mom, sign in [("phi", "p", 1), ("chi", "q", -1)]:
        v, fx, fz = sample(name)
        normal_deriv = sample(mom)[0]
        grad = np.stack(
            [alpha * normal_deriv + b[:, 0] * fx + b[:, 2] * fz, fx, np.zeros(n), fz], axis=1
        )
        T += sign * grad[:, :, None] * grad[:, None, :]
        fields.append(v)
    V = coupling * (fields[0] * fields[1]) ** 2
    T = inv @ T @ inv - inv * (0.5 * contract("nab,nab->n", inv, T) + V)[:, None, None]
    direction = np.stack([np.sqrt(1 - sphere.mu**2), np.zeros(n), sphere.mu], axis=1)

    def integral(tensor, index):
        return sphere.r**2 * (sphere.weights @ (direction * tensor[:, index, 1:]).sum(axis=1))

    return np.array(
        [integral(det[:, None, None] * T, i) for i in (0, 3)] + [integral(grav, i) for i in (0, 3)]
    )
