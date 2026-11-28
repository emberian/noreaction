"""Exact gravitational and tidal field synthesis by swarms of heavy void motes (Find 62).

Computes in SI units:
1. Exact Schur-complement / SDP support function of the joint convex hull of (g, E_ij) achievable
   by N equal masses m on R_min <= r_a <= R_max:
       tr(H) = 0,  H = H^T,  [[1, u^T], [u, (I + H)/3]] >= 0.
2. Sharp zero-tide tractor-beam ceiling |g| <= (1 / sqrt(3)) G N m / R_min^2 for every N >= 3,
   verified both by linear programming over azimuthal rings and by explicit N-mote ring construction
   at latitude cos(theta) = 1 / sqrt(3) (matching Lean 4's `zero_tide_tractor_le_bound`).
3. Exact zero-g pure-tidal Weyl triangle for all even N >= 4 via column-equalized antipodal pairs
   and tetrahedral quadruples, plus closed-polygon fan parameterization for general finite N.
4. Sharp subluminal tidal slew-rate bounds: 6 G N m v_max / R_min^4 (spectral) and
   3 sqrt(6) G N m v_max / R_min^4 (Frobenius), plus Orion's Arm 'Black Angel' 10,000 km halo audit.
"""
import argparse
import json
from math import pi, sqrt

import numpy as np
from scipy.constants import G, c, g as g0
from scipy.optimize import brentq, linprog


def fields(n, s):
    """Dimensionless mean acceleration u and tidal tensor H in units GNm/Rmin^2 and GNm/Rmin^3."""
    g_vec = (s[:, None] ** 2 * n).mean(axis=0)
    q_mat = (n.T * s**3) @ n / len(n)
    return g_vec, 3.0 * q_mat - np.trace(q_mat) * np.eye(3)


def support(b, a_mat):
    """Exact support maximum of b.u + tr(A H) over the joint convex hull via secular equation."""
    a_sym = 0.5 * (a_mat + a_mat.T)
    h, u_eig = np.linalg.eigh(3.0 * a_sym)
    f = 0.5 * (u_eig.T @ b)
    gap = h[-1] - h
    top = gap <= 32.0 * np.finfo(float).eps * max(1.0, float(abs(h).max()))
    y = np.zeros(3)
    y[~top] = f[~top] / gap[~top]
    if np.linalg.norm(f[top]) <= 1e-14 * max(1.0, float(np.linalg.norm(f))) and y @ y <= 1.0:
        y[np.flatnonzero(top)[0]] = sqrt(1.0 - float(y @ y))
    else:
        def secular(delta):
            return float(np.linalg.norm(f / (gap + delta)) - 1.0)

        delta = brentq(secular, 1e-30, max(1.0, 2.0 * float(np.linalg.norm(f))), xtol=1e-29)
        y = f / (gap + delta)
    n = u_eig @ y
    return n, float(b @ n + 3.0 * (n @ a_sym @ n) - np.trace(a_sym))


def tractor_lp(smin):
    s, z = np.meshgrid(np.linspace(smin, 1.0, 13), np.r_[np.linspace(-1.0, 1.0, 95), 1.0 / sqrt(3.0)])
    s, z = s.ravel(), z.ravel()
    res = linprog(
        -s * s * z,
        A_eq=[np.ones(len(z)), s**3 * (3.0 * z * z - 1.0)],
        b_eq=[1.0, 0.0],
        bounds=(0.0, None),
        method="highs",
    )
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun)


def spectral_witness(q, n_motes):
    """Construct exact equal-mass unit vectors on r = R_min realizing g = 0 and Q = diag(q) for even N >= 4."""
    sets = []
    rem = n_motes
    if rem % 4 == 2:
        x_mat = np.diag(np.sqrt(3.0 * q))
        free = [0, 1, 2]
        for _ in range(2):
            i = min(free, key=lambda k: float(x_mat[:, k] @ x_mat[:, k]))
            j = max(free, key=lambda k: float(x_mat[:, k] @ x_mat[:, k]))
            if i == j or abs(float(x_mat[:, i] @ x_mat[:, i]) - 1.0) < 1e-14:
                break
            u, v = x_mat[:, i].copy(), x_mat[:, j].copy()

            def gap(angle, u_vec=u, v_vec=v):
                w = np.cos(angle) * u_vec + np.sin(angle) * v_vec
                return float(w @ w - 1.0)

            angle = brentq(gap, 0.0, 0.5 * pi) if gap(0.5 * pi) > 0.0 else 0.5 * pi
            x_mat[:, i] = np.cos(angle) * u + np.sin(angle) * v
            x_mat[:, j] = -np.sin(angle) * u + np.cos(angle) * v
            free.remove(i)
        sets.extend([x_mat.T, -x_mat.T])
        rem -= 6
    signs = np.array([[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]])
    sets.extend([signs * np.sqrt(q)] * (rem // 4))
    return np.vstack(sets)


def closed_triangle(s):
    a = s * s
    if 2.0 * max(a) > sum(a) + 1e-14:
        return None
    u = float(np.clip((a[2] ** 2 - a[0] ** 2 - a[1] ** 2) / (2.0 * a[0] * a[1]), -1.0, 1.0))
    n1 = np.array([1.0, 0.0, 0.0])
    n2 = np.array([u, sqrt(1.0 - u * u), 0.0])
    n3 = -(a[0] * n1 + a[1] * n2) / a[2]
    return np.linalg.eigvalsh(fields(np.array([n1, n2, n3]), s)[1]).tolist()


def polygon_spectrum(s, diagonals, twists):
    if len(diagonals) != len(s) + 1 or len(twists) != len(s) or diagonals[0] != 0.0 or diagonals[-1] != 0.0:
        raise ValueError("Need N+1 fan lengths with zero endpoints and N twist angles.")
    n = []
    pos = np.zeros(3)
    for length, next_norm, twist in zip(s * s, diagonals[1:], twists):
        old = float(np.linalg.norm(pos))
        if next_norm < abs(old - length) - 1e-11 or next_norm > old + length + 1e-11:
            raise ValueError("Fan lengths violate a triangle inequality.")
        if old < 1e-12:
            polar, az = twist
            direction = np.array([np.sin(polar) * np.cos(az), np.sin(polar) * np.sin(az), np.cos(polar)])
        else:
            axis = pos / old
            ref = np.eye(3)[int(np.argmin(abs(axis)))]
            u = np.cross(axis, ref)
            u /= np.linalg.norm(u)
            if abs(next_norm - abs(old - length)) < 1e-13:
                cos_theta = -1.0
            elif abs(next_norm - (old + length)) < 1e-13:
                cos_theta = 1.0
            else:
                cos_theta = float(np.clip((next_norm**2 - old**2 - length**2) / (2.0 * old * length), -1.0, 1.0))
            angle = twist[1]
            direction = cos_theta * axis + sqrt(1.0 - cos_theta**2) * (np.cos(angle) * u + np.sin(angle) * np.cross(axis, u))
        pos = pos + length * direction
        n.append(direction)
    g_vec, e_mat = fields(np.array(n), s)
    return dict(
        sorted_eigenvalues_dimensionless=np.linalg.eigvalsh(e_mat).tolist(),
        force_closure_residual=float(np.linalg.norm(g_vec)),
        directions=np.array(n).tolist(),
    )


def black_angel_audit(halo_radius_m=1.0e7, target_g_m_s2=g0):
    """Audit OA's 'Black Angel' (eg-article/4802a9aa5ef30) 10,000 km halo around a central singularity:
    M_sing = g R^2 / G for 1g surface gravity at R = 10,000 km, vs. total zero-tide swarm mass needed
    to synthesize 1g at standoff R_min.
    """
    m_earth = 5.9722e24
    m_1g_at_halo = target_g_m_s2 * halo_radius_m**2 / G
    m_zero_tide_tractor_at_halo = sqrt(3.0) * m_1g_at_halo
    return dict(
        halo_radius_m=halo_radius_m,
        central_mass_for_1g_at_10000km_kg=m_1g_at_halo,
        central_mass_in_Earth_masses=m_1g_at_halo / m_earth,
        radial_tidal_gradient_2g_over_R_per_s2=2.0 * target_g_m_s2 / halo_radius_m,
        zero_tide_swarm_mass_at_10000km_for_1g_kg=m_zero_tide_tractor_at_halo,
        zero_tide_swarm_mass_at_100m_for_1g_kg=sqrt(3.0) * target_g_m_s2 * 100.0**2 / G,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--number", type=int, default=12)
    for k, v in dict(mass=1e12, rmin=100.0, rmax=300.0, vmax=1000.0).items():
        p.add_argument("--" + k, type=float, default=v)
    p.add_argument(
        "--moment-eigenvalues",
        nargs=3,
        type=float,
        default=[0.06, 0.26, 0.68],
        help="trace-one quadrupole moment eigenvalues for the zero-g witness",
    )
    p.add_argument("--polygon-json", help="JSON object with radii_m[N], diagonals[N+1] and angles_rad[N][2]")
    a = p.parse_args()
    q = np.array(a.moment_eigenvalues, dtype=float)
    if (
        a.number < 1
        or min(a.mass, a.rmin) <= 0.0
        or a.rmax < a.rmin
        or not 0.0 <= a.vmax < c
        or min(q) < 0.0
        or abs(float(sum(q)) - 1.0) > 1e-12
    ):
        p.error("Use positive dimensions, a valid shell, speed, and trace-one PSD moment.")

    n_motes = a.number
    gscale = G * n_motes * a.mass / a.rmin**2
    escale = gscale / a.rmin
    lp_frac = tractor_lp(a.rmin / a.rmax)
    assert abs(lp_frac - 1.0 / sqrt(3.0)) < 1e-10

    out = dict(
        inputs=vars(a),
        scales_g_m_s2_and_E_s_2=[gscale, escale],
        tractor_LP_hull_fraction=lp_frac,
        exact_one_over_sqrt3=1.0 / sqrt(3.0),
        zero_tide_finite_N_feasible=n_motes >= 3,
        zero_g_hull_sorted_vertices_s_2=(escale * np.array([[-1.0, -1.0, 2.0], [-1.0, 0.5, 0.5], [0.0, 0.0, 0.0]])).tolist(),
        black_angel_10000km_audit=black_angel_audit(),
    )
    if n_motes >= 3:
        az = 2.0 * pi * np.arange(n_motes) / n_motes
        n = np.column_stack((np.cos(az) * sqrt(2.0 / 3.0), np.sin(az) * sqrt(2.0 / 3.0), np.full(n_motes, 1.0 / sqrt(3.0))))
        g_vec, e_mat = fields(n, np.ones(n_motes))
        max_tide_err = float(escale * abs(e_mat).max())
        assert max_tide_err < 1e-14
        out.update(
            tractor_max_m_s2=gscale / sqrt(3.0),
            tractor_witness_g_m_s2=(g_vec * gscale).tolist(),
            tractor_witness_max_abs_E_s_2=max_tide_err,
        )
    if n_motes >= 4 and n_motes % 2 == 0:
        n = spectral_witness(q, n_motes)
        g_vec, e_mat = fields(n, np.ones(n_motes))
        assert float(np.linalg.norm(g_vec)) < 1e-13
        out.update(
            zero_g_witness_directions=n.tolist(),
            zero_g_witness_residual_m_s2=float(np.linalg.norm(g_vec) * gscale),
            max_direction_norm_error=float(max(abs(np.linalg.norm(n, axis=1) - 1.0))),
            zero_g_witness_eigenvalues_s_2=(np.linalg.eigvalsh(e_mat) * escale).tolist(),
        )
    if n_motes == 2:
        out["finite_zero_g_sorted_spectra"] = "t*(-1,-1,2)*Escale, (Rmin/Rmax)^3 <= t <= 1"
    if n_motes == 3:
        out["finite_zero_g_example_sorted"] = closed_triangle(np.array([1.0, 1.0, a.rmin / a.rmax]))
    if a.polygon_json:
        poly = json.loads(a.polygon_json)
        r = np.array(poly["radii_m"], dtype=float)
        if len(r) != n_motes or min(r) < a.rmin or max(r) > a.rmax:
            p.error("Polygon radii must lie in the shell and match --number.")
        out["finite_zero_g_polygon"] = polygon_spectrum(a.rmin / r, poly["diagonals"], poly["angles_rad"])
    elif n_motes >= 2:
        fan = np.sin(pi * np.arange(n_motes + 1) / n_motes) / np.sin(pi / n_motes)
        fan[-1] = 0.0
        out["finite_zero_g_polygon"] = polygon_spectrum(np.ones(n_motes), fan, [(0.5 * pi, 0.0)] * n_motes)

    direction, value = support(np.array([0.4, -0.7, 0.2]), np.array([[0.1, 0.2, 0.0], [0.2, -0.4, 0.1], [0.0, 0.1, 0.3]]))
    radial = a.rmax > a.rmin
    scale = escale * a.vmax / a.rmin
    out.update(
        support_example_unit_direction=direction.tolist(),
        support_example_value=value,
        max_spectral_slew_per_s3=scale * (6.0 if radial else 3.0),
        max_Frobenius_slew_per_s3=scale * (3.0 * sqrt(6.0) if radial else 3.0 * sqrt(2.0)),
    )
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
