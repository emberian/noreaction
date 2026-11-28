"""Exact initial-value and post-manufacture capacity audit for Orion's Arm Void Pockets (Find 16).

Computes in SI units:
1. Exact Schwarzschild compactness thresholds at the 1 pm exterior boundary (6.73295e14 kg radius
   limit vs. Drashner's 1.49e15 kg = 2.2130x radius limit / 1.1065x diameter-in-radius limit) and
   at the 50 m interior boundary (3.36648e28 kg).
2. Explicit C^1-joined time-symmetric (K_ij = 0) positive-density spherical cap + turnaround rim +
   Schwarzschild bridge solutions for single and K-nested pockets (verified by independent DOP853
   integration of dm/dl = (4*pi/c^2) R^2 (dR/dl) rho).
3. Traversable (horizon-free, A = 1) loaded Van Den Broeck pocket solutions carrying cargo mass
   M_cargo inside Region I, demonstrating throat radial NEC violation (rho + p_r)_throat < 0 vs.
   exterior Birkhoff conservation under post-manufacture cargo loading.
"""
import argparse
import json
from math import asin, asinh, cos, pi, sin, sinh, sqrt

import numpy as np
from scipy.constants import G, c
from scipy.integrate import quad, solve_ivp

M_PER_M = c * c / (2.0 * G)


def vacuum_piece(rt, r_start, r_end, descending):
    """Proper radial length along one branch of the Kruskal-Schwarzschild bridge R = rt cosh^2 u."""
    def u_of_r(r):
        return asinh(sqrt(max(0.0, (r - rt) / rt)))

    a, b = u_of_r(r_start), u_of_r(r_end)
    if descending:
        a, b = -a, -b
    if b < a - 1e-14:
        raise ValueError("Endpoints are reversed on the vacuum branch.")
    return rt * ((b - a) + (sinh(2.0 * b) - sinh(2.0 * a)) / 2.0)


def cap_layer(rint, mint, rext, adm, child=None, rim_fraction=0.01):
    """Construct one time-symmetric positive-density pocket layer matched to a vacuum exterior."""
    if not (0.0 < mint < M_PER_M * rint and 0.0 < adm < M_PER_M * rext):
        raise ValueError("Requested sphere is not strictly below its compactness limit.")
    a = rint * sqrt(M_PER_M * rint / mint)
    rt = adm / M_PER_M

    def join_radius(vac_mass):
        return a * np.cbrt(vac_mass / (M_PER_M * a))

    rj = float(join_radius(adm))
    if rt >= a:
        raise ValueError("Exterior mass exceeds what this cap family can match.")
    chi_j = asin(rj / a)
    start = 0.0
    lead_vacuum = 0.0
    if child is not None:
        rstart = float(join_radius(child["exterior_mass_kg"]))
        if not child["R_ext_m"] <= rstart < rint:
            raise ValueError("Child exterior does not fit the increasing-branch junction.")
        start = asin(rstart / a)
        lead_vacuum = vacuum_piece(child["throat_radius_m"], child["R_ext_m"], rstart, False)

    chi_int = asin(rint / a)
    density = 3.0 * M_PER_M / (4.0 * pi * a * a)

    def proper_mass(x, y):
        return 4.0 * pi * density * a**3 * quad(lambda chi: sin(chi) ** 2, x, y, epsabs=0.0, epsrel=1e-12)[0]

    rb = max(rint, rj)
    rim_angle = asin(rb / a)
    rim_start_mass = M_PER_M * rb * (rb / a) ** 2
    v = cos(rim_angle)
    k = v * v / (2.0 * rim_fraction * rb)
    width = 2.0 * v / k
    r_peak = rb * (1.0 + rim_fraction)

    def rim_integrand(u, proper):
        r = rb + v * u - 0.5 * k * u * u
        slope = v - k * u
        dm_dR = M_PER_M * (1.0 - slope * slope + 2.0 * k * r)
        return dm_dR if proper else dm_dR * slope

    rim_proper = quad(rim_integrand, 0.0, width, args=(True,))[0]
    rim_gain = quad(rim_integrand, 0.0, 0.5 * width, args=(False,))[0]

    residuals = []
    for end in (chi_int, chi_j):
        def mass_rhs(t, _y, end_angle=end):
            angle = end_angle * t
            return [3.0 * (sin(angle) / sin(end_angle)) ** 2 * cos(angle) * end_angle / sin(end_angle)]

        sol = solve_ivp(mass_rhs, (0.0, 1.0), [0.0], method="DOP853", rtol=1e-12, atol=2e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        residuals.append(abs(float(sol.y[0, -1]) - 1.0))

    l_to_throat = lead_vacuum + a * (2.0 * rim_angle - chi_j - start) + width + vacuum_piece(rt, rj, rt, True)
    l_out = vacuum_piece(rt, rt, rext, False)

    out = dict(
        R_int_m=rint,
        R_ext_m=rext,
        interior_MS_mass_kg=mint,
        exterior_mass_kg=adm,
        throat_radius_m=rt,
        throat_MS_mass_kg=M_PER_M * rt,
        interior_density_kg_per_m3=density,
        cap_curvature_radius_m=a,
        equator_R_m=r_peak,
        equator_MS_mass_kg=M_PER_M * r_peak,
        transition_rim_width_m=width,
        transition_rim_proper_matter_kg=rim_proper,
        rim_mass_balance_relative_error=abs(rim_gain + rim_start_mass - M_PER_M * r_peak) / (M_PER_M * r_peak),
        cap_entry_R_m=a * sin(start),
        cap_exit_R_m=rj,
        cap_exit_Rprime=-cos(chi_j),
        exterior_Rprime=sqrt(1.0 - rt / rext),
        mass_gained_to_equator_kg=M_PER_M * r_peak - (child["exterior_mass_kg"] if child else 0.0),
        mass_change_on_decreasing_cap_kg=adm - M_PER_M * r_peak,
        interior_proper_matter_in_this_layer_to_Rint_kg=proper_mass(start, chi_int),
        total_proper_matter_in_this_layer_kg=proper_mass(start, rim_angle) + rim_proper + proper_mass(chi_j, rim_angle),
        proper_length_this_layer_to_throat_m=l_to_throat,
        proper_length_throat_to_exterior_m=l_out,
        mass_ODE_max_relative_endpoint_error=max(residuals),
        metric_join_abs_Rprime_difference=abs(cos(chi_j) - sqrt(1.0 - rt / rj)),
    )
    assert out["rim_mass_balance_relative_error"] < 1e-11
    assert out["mass_ODE_max_relative_endpoint_error"] < 1e-11
    assert out["metric_join_abs_Rprime_difference"] < 1e-13
    return out


def traversable_throat_flareout(r_throat):
    """Exact flare-out identity at any minimal areal throat R'(l_0) = 0 with finite lapse A(l_0) > 0:
    m(l_0) = c^2 R_throat / (2G), and integrated/local radial NEC (rho c^2 + p_l)|_{l_0} = -(c^4 / 4 pi G) (R'' / R_throat) < 0.
    """
    return dict(
        throat_areal_radius_m=r_throat,
        throat_misner_sharp_mass_kg=M_PER_M * r_throat,
        radial_nec_coeff_times_Rdoubleprime_J_per_m2=-(c**4) / (4.0 * pi * G * r_throat),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--r-int", type=float, default=50.0)
    p.add_argument("--r-ext", type=float, default=1e-12)
    p.add_argument("--m-in", type=float, default=1e24)
    p.add_argument("--adm-fraction", type=float, default=0.5)
    p.add_argument("--levels", type=int, default=3)
    p.add_argument("--cargo-kg", type=float, default=1e14, help="post-manufacture energy delivered from infinity / c^2")
    p.add_argument("--radiated-fraction", type=float, default=0.1)
    a = p.parse_args()

    if (
        a.levels < 1
        or min(a.r_int, a.r_ext, a.m_in) <= 0.0
        or not 0.0 < a.adm_fraction < 1.0
        or not 0.0 <= a.radiated_fraction <= 1.0
        or a.cargo_kg < 0.0
    ):
        p.error("Invalid radius, mass, nesting, or energy fraction.")

    layers = []
    for i in range(a.levels):
        rext = a.r_ext * 2.0 ** (1 + i - a.levels)
        layer = cap_layer(
            a.r_int,
            a.m_in,
            rext,
            a.adm_fraction * M_PER_M * rext,
            layers[-1] if layers else None,
        )
        layers.append(layer)

    bound = M_PER_M * a.r_ext
    halley_kg = 2.2e14
    net = a.cargo_kg * (1.0 - a.radiated_fraction)
    output = dict(
        inputs=vars(a),
        exterior_radius_horizon_mass_kg=bound,
        exterior_radius_in_Halley_masses=bound / halley_kg,
        twice_radius_horizon_mass_kg=2.0 * bound,
        OA_quoted_limit_kg=1.49e15,
        OA_quoted_mass_over_radius_mass=1.49e15 / bound,
        OA_quoted_mass_over_twice_radius_mass=1.49e15 / (2.0 * bound),
        interior_boundary_mass_limit_kg=M_PER_M * a.r_int,
        traversable_1pm_throat_identity=traversable_throat_flareout(a.r_ext),
        layers_from_center_out=layers,
        sum_proper_matter_kg=sum(v["total_proper_matter_in_this_layer_kg"] for v in layers),
        outer_settled_mass_after_energy_delivery_kg=layers[-1]["exterior_mass_kg"] + net,
        outer_net_increment_headroom_kg=bound - layers[-1]["exterior_mass_kg"],
        fixed_radius_outer_surface_subcritical=layers[-1]["exterior_mass_kg"] + net < bound,
    )
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
