"""Schwarzschild kugelblitz evaporation, radiative/particle feeding, and delayed stabilization (Find 20).

Computes in SI units:
1. Exact evaporation lifetimes and 1-second-remaining masses under naive photon-only Stefan-Boltzmann
   (228.232 tonnes, reproducing Bowers / Wisniewski in tid=2644), the Ukwatta-MacGibbon (2016)
   Standard Evaporation Model with Page greybody factors and QCD/EW species (1,338.866 tonnes; a
   228-tonne hole actually has 4.938 ms left!), and Crane-Westmoreland (2009) Eq. 4.
2. Primary-source audit of OA's 'Hawking's Knot' temperature formula (6.66e19 eV*kg/M vs. true
   hbar*c^3/(8*pi*G) = 1.0577e19 eV*kg/M, diagnosing substitution of Planck's h for hbar = h / 2pi).
3. Relativistic photon and massive-particle geodesic capture cross-sections, Thomson Eddington limit
   comparison, a reference photon energy hc / R_s at wavelength R_s,
   and Breit-Wheeler QED + hard Born gamma-gluon QCD optical depths across a 20-mile standoff.
4. Exact linear delay-differential stability margins (s - lambda_u + K_p exp(-s*tau) = 0, solvable
   iff lambda_u * tau < 1), exact actuator-saturated reachability floor M_b, nonlinear DDE trajectories
   via method of steps, and scheduled bang-trim recovery.
"""
import argparse
import json
from math import acos, exp, expm1, log, log1p, pi, sqrt, tanh

import numpy as np
from scipy.constants import G, alpha as em, c, e, g, h, hbar, m_p, physical_constants, sigma
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import lambertw

GEV = 1e9 * e
RG = 2.0 * G / c**2
TG = hbar * c**3 / (8.0 * pi * G * GEV)  # k_B T in GeV is TG / M
HBARC = hbar * c / GEV
SB = hbar * c**4 / (15360.0 * pi * G**2)
HOT = 8.0e17
ME = physical_constants["electron mass energy equivalent in MeV"][0] / 1000.0
RE = physical_constants["classical electron radius"][0]
SIGMA_THOMSON = (8.0 * pi / 3.0) * RE**2

# Ukwatta et al. (2016), arXiv:1510.04372v3 Eqs. 14-19 & Fig. 5:
# (degrees of freedom * integrated spin greybody weight, threshold m_i c^2 / x_peak in GeV)
SPEC = [(6 * 3.79, 0.0), (2 * 1.56, 0.0), (16 * 1.56, 0.0)]
SPEC += [(4 * 3.68, m / 4.53) for m in (0.000511, 0.10566, 1.7769)]
SPEC += [
    (12 * phi, m / xp)
    for m, phi, xp in (
        (0.0022, 3.72, 4.49),
        (0.0047, 3.75, 4.44),
        (0.095, 3.75, 4.44),
        (1.275, 3.72, 4.49),
        (4.18, 3.75, 4.44),
        (172.8, 3.72, 4.49),
    )
]
SPEC += [(6 * 1.56, 80.38 / 6.04), (3 * 1.56, 91.19 / 6.04), (6.89, 125.1 / 2.66)]
WEIGHTS = np.array([w for w, _ in SPEC])
SCALES = np.array([t / TG for _, t in SPEC])
NORMAL = HOT / sum(WEIGHTS)
BREAKS = sorted(TG / t for _, t in SPEC if t > 0.0)

# Crane & Westmoreland (2009), arXiv:0908.1803v1 Eq. 4
CW_COEF = 1.06e-20 / (RG * c) ** 2
CW_WEIGHTS = np.r_[0.963, 0.569 * np.array([1, 6, 3, 1, 3, 3, 3])]
CW_SCALES = np.array([0.10, 0.0234, 0.066, 0.11, 0.394, 0.413, 1.17, 38.0]) / TG


def coefficient(m, model):
    if model == "surface_SB":
        return SB
    if model == "SEM_steps":
        return float(NORMAL * sum(WEIGHTS[SCALES * m <= 1.0]))
    if model == "SEM_smooth":
        return float(NORMAL * (WEIGHTS @ np.exp(-SCALES * m)))
    if model == "CW":
        return float(CW_COEF * (1.569 + CW_WEIGHTS @ np.exp(-CW_SCALES * m)))
    raise ValueError(model)


def rate(m, model="SEM_smooth"):
    return coefficient(m, model) / m**2


def growth(m, model="SEM_smooth"):
    ap = 0.0
    if model == "SEM_smooth":
        ap = float(-NORMAL * ((WEIGHTS * SCALES) @ np.exp(-SCALES * m)))
    if model == "CW":
        ap = float(-CW_COEF * ((CW_WEIGHTS * CW_SCALES) @ np.exp(-CW_SCALES * m)))
    return 2.0 * coefficient(m, model) / m**3 - ap / m**2


def lifetime(m, model):
    if model == "CW_to_SEM":
        transition = TG / 100.0
        hot = min(m, transition)
        tail = (
            quad(lambda z: z * z / coefficient(z, "CW"), transition, m, epsabs=0.0, epsrel=1e-11)[0]
            if m > transition
            else 0.0
        )
        return hot**3 / (3.0 * HOT) + tail
    edges = [0.0] + ([x for x in BREAKS if x < m] if model == "SEM_steps" else []) + [m]
    if model in ("SEM_steps", "surface_SB"):
        return sum(
            (hi - lo) * (hi**2 + hi * lo + lo**2) / (3.0 * coefficient(0.5 * (lo + hi), model))
            for lo, hi in zip(edges, edges[1:])
        )
    return m**3 * quad(lambda u: u * u / coefficient(m * u, model), 0.0, 1.0, epsabs=0.0, epsrel=1e-10)[0]


def evaporation_arc(m, model):
    life = lifetime(m, model)
    edges = BREAKS if model == "SEM_steps" else [TG / 100.0] if model == "CW_to_SEM" else []
    splits = [m] + sorted((x for x in edges if x < m), reverse=True) + [0.0]
    x, elapsed = 1.0, 0.0
    for hi, lo in zip(splits, splits[1:]):
        part = model
        if model == "CW_to_SEM":
            part = "CW" if hi > TG / 100.0 else "SEM_steps"
        coef = coefficient(0.5 * (hi + lo), part)

        def rhs(_t, y, part_model=part, c_val=coef):
            value = c_val if part_model in ("SEM_steps", "surface_SB") else coefficient(m * np.cbrt(max(0.0, y[0])), part_model)
            return [-3.0 * value * life / m**3]

        span = (lifetime(hi, model) - lifetime(lo, model)) / life
        sol = solve_ivp(rhs, (0.0, span), [x], rtol=1e-11, atol=5e-14, method="DOP853")
        if not sol.success:
            raise RuntimeError(sol.message)
        elapsed += span
        x = float(sol.y[0, -1])
    assert abs(x) < 1e-10
    return dict(
        initial_mass_kg=m,
        lifetime_s=life,
        residual_Mcubed_over_initial_cubed=x,
        integrated_fraction_of_lifetime=elapsed,
    )


def direct_photons(x):
    shape = 1.0
    if x > 2.0:
        z = log(x) - 1.908
        shape = exp((-0.0962 - 1.982 * z) * (1.0 + tanh(20.0 * z)))
    return 1.13e19 * x**6 / expm1(x) * shape


def beam_depths(m, d, cut, beam_factor):
    """Partial head-on QED (gamma gamma -> e+ e-) and hard Born QCD (gamma g -> q qbar) optical depths."""
    rs = RG * m
    r0 = cut * rs
    if d <= r0:
        raise ValueError("Standoff lies inside the transport integration cutoff.")
    temp = TG / m
    eb = beam_factor * h * c / (rs * GEV)

    def integrand(x, channel):
        energy = temp * x
        s = 4.0 * eb * energy
        end = d
        if channel == "QED":
            z = 4.0 * ME**2 / s
            if z >= 1.0:
                return 0.0
            beta = sqrt(1.0 - z)
            logarithm = 2.0 * log1p(beta) - log(z)
            cross = 0.5 * pi * RE**2 * z * ((3.0 - beta**4) * logarithm - 2.0 * beta * (2.0 - beta**2))
            count = 1.0
        else:
            if s < 100.0:
                return 0.0
            alphas = 0.118 / (1.0 + 0.118 * (11.0 - 10.0 / 3.0) / (4.0 * pi) * log(s / 91.1876**2))
            cross = pi * em * alphas * (2.0 / 3.0) * (2.0 * log(3.0) - 1.0) * HBARC**2 / s
            count = 8.0
            end = min(end, 2.0 * HBARC * energy / 0.2**2)
            if end <= r0:
                return 0.0
        column = (1.0 / r0 - 1.0 / end) / (4.0 * pi * c)
        return 2.0 * column * cross * count * temp * direct_photons(x)

    depths = []
    for channel in ("QED", "QCD"):
        lo = 1.0 / temp
        if channel == "QED":
            lo = max(lo, ME**2 / (eb * temp))
        else:
            lo = max(lo, 25.0 / (eb * temp), r0 * 0.2**2 / (2.0 * HBARC * temp))
        points = [v for v in (2.0, exp(1.908)) if lo < v < 100.0]
        depth = quad(integrand, lo, 100.0, args=(channel,), points=points, epsabs=0.0, epsrel=1e-8)[0] if lo < 100.0 else 0.0
        depths.append(depth)
    return dict(
        feed_photon_GeV=eb,
        inner_transport_radius_m=r0,
        tau_direct_gamma_gamma_to_ee=depths[0],
        tau_hard_gamma_gluon_to_uds=depths[1],
    )


def recoverability(m0, umax, delay, queued):
    star = brentq(lambda m: rate(m) - umax, m0 * 1e-8, m0)

    def rhs(_t, y):
        m = star * np.cbrt(y[0])
        return [3.0 * (coefficient(m, "SEM_smooth") - queued * m * m) / star**3]

    sol = solve_ivp(rhs, (0.0, delay), [1.0], method="DOP853", rtol=1e-11, atol=1e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    floor = float(star * np.cbrt(sol.y[0, -1]))
    return dict(
        max_feed_separatrix_kg=star,
        strict_initial_floor_kg=floor,
        supremum_recoverable_mass_drop_kg=m0 - floor,
    )


def scheduled_rescue(m0, initial, queued, umax, delay, boundary):
    if initial <= boundary["strict_initial_floor_kg"]:
        return dict(initial_kg=initial, return_possible=False)

    def rhs(_t, y):
        m = m0 * np.cbrt(max(y[0], 0.0))
        return [3.0 * (queued * m * m - coefficient(m, "SEM_smooth")) / m0**3]

    sol = solve_ivp(rhs, (0.0, delay), [(initial / m0) ** 3], method="DOP853", rtol=1e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    arrival = float(m0 * np.cbrt(sol.y[0, -1]))
    hold = quad(lambda m: 1.0 / (umax - rate(m)), arrival, m0, epsrel=2e-10)[0]
    return dict(
        initial_kg=initial,
        return_possible=True,
        first_new_feed_arrival_mass_kg=arrival,
        send_full_for_s=hold,
        return_to_trim_at_s=delay + hold,
    )


def proportional_gain_window(lam, delay):
    """Open stabilizing gain interval for the positive-growth delayed plant."""
    if not 0.0 < lam * delay < 1.0:
        return None

    def gain_boundary(x):
        if x == 0.0:
            return 1.0 - lam * delay
        if x == 0.5 * pi:
            return -lam * delay
        return x / np.tan(x) - lam * delay

    theta = brentq(gain_boundary, 0.0, 0.5 * pi)
    return [lam, float(theta / (delay * np.sin(theta)))]


def margins(m, k, delay):
    lam = growth(m)
    gains = proportional_gain_window(lam, delay)
    base = dict(
        lambda_u_per_s=lam,
        kp_per_s=k,
        open_gain_interval_at_this_delay_per_s=gains,
        supremum_delay_any_P_gain_s=1.0 / lam,
    )
    if k <= lam:
        return dict(**base, locally_asymptotically_stable=False)
    w = sqrt((k - lam) * (k + lam))
    angle = acos(lam / k)
    argument = -k * delay * exp(-lam * delay)
    wr = -1.0 if abs(argument + 1.0 / np.e) < 2e-16 else float(lambertw(argument).real)
    out = dict(
        **base,
        crossover_rad_per_s=w,
        critical_total_delay_s=angle / w,
        additional_delay_margin_s=angle / w - delay,
        phase_margin_rad=angle - w * delay,
        locally_asymptotically_stable=delay < angle / w,
        hopf_characteristic_residual_over_lambda=abs(1j * w - lam + k * np.exp(-1j * angle)) / lam,
        rightmost_pole_real_per_s=lam + wr / delay,
    )
    assert out["hopf_characteristic_residual_over_lambda"] < 1e-14
    return out


def dde(m0, k, umax, delay, initial_ratio):
    trim = rate(m0)
    span = min(150, max(12, int(np.ceil(12.0 / (growth(m0) * delay)))))
    values = [initial_ratio]
    prev = None
    for j in range(span):
        def rhs(t, y, prev_fn=prev):
            ratio = 1.0 if prev_fn is None else prev_fn(t - 1.0)[0]
            feed = np.clip(trim - k * m0 * (ratio - 1.0), 0.0, umax)
            m = m0 * np.cbrt(max(0.0, y[0]))
            return [3.0 * delay * (m * m * feed - coefficient(m, "SEM_smooth")) / m0**3]

        def vanished(_t, y):
            return y[0]

        vanished.terminal = True
        vanished.direction = -1
        sol = solve_ivp(
            rhs,
            (j, j + 1),
            [values[-1] ** 3],
            rtol=1e-10,
            atol=2e-13,
            method="DOP853",
            dense_output=True,
            events=vanished,
            max_step=0.25,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        if len(sol.t_events[0]):
            return dict(
                initial_ratio=initial_ratio,
                evaporated_at_s=float(sol.t_events[0][0] * delay),
                interval_end_mass_ratios=values,
            )
        prev = lambda t, interp=sol.sol: np.cbrt(interp(t))
        values.append(float(np.cbrt(sol.y[0, -1])))
    return dict(initial_ratio=initial_ratio, duration_s=span * delay, interval_end_mass_ratios=values)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name, value in dict(
        m0=1e5,
        distance_m=32186.88,
        kp_over_lambda=2.0,
        max_over_trim=2.0,
        matter_beta=0.1,
        transport_cut_rs=30.0,
        beam_energy_factor=1.0,
    ).items():
        p.add_argument("--" + name.replace("_", "-"), type=float, default=value)
    a = p.parse_args()
    if (
        not 1e5 <= a.m0 <= 1e10
        or a.distance_m <= 0.0
        or a.kp_over_lambda <= 0.0
        or a.max_over_trim <= 1.0
        or not 0.0 < a.matter_beta < 1.0
        or a.transport_cut_rs < 3.0
        or a.beam_energy_factor < 1.0
    ):
        p.error("Use the stated mass range, positive gain/distance, feed headroom and valid beam.")

    d = a.distance_m
    delay = 2.0 * d / c
    k = a.kp_over_lambda * growth(a.m0)
    umax = a.max_over_trim * rate(a.m0)

    # Hawking's Knot (eg-article/49a58545cf19f) audit:
    # Article writes k_b T = 6.66E19 eV kg / M, using Planck h instead of hbar = h / (2*pi).
    true_eV_kg = TG * 1e9
    h_instead_of_hbar_eV_kg = (h * c**3 / (8.0 * pi * G * e))
    hawkings_knot_audit = dict(
        true_kT_times_M_eV_kg=true_eV_kg,
        OA_hawkings_knot_quoted_eV_kg=6.66e19,
        using_h_instead_of_hbar_eV_kg=h_instead_of_hbar_eV_kg,
        ratio_quoted_to_true=6.66e19 / true_eV_kg,
        two_pi=2.0 * pi,
    )

    rows = []
    for m in np.geomspace(1e5, 1e10, 21):
        rs = RG * m
        power = rate(m, "SEM_steps") * c * c
        l_edd_thomson = 4.0 * pi * G * m * m_p * c / SIGMA_THOMSON
        flux = power / (4.0 * pi * d * d)
        cap = 27.0 * pi * rs**2 / 4.0
        disc = sqrt(1.0 + 8.0 * a.matter_beta**2)
        xc = 2.0 + 4.0 / (1.0 + disc)
        row = dict(
            M_kg=float(m),
            Rs_and_max_lambda_m=rs,
            kT_GeV=TG / m,
            sigma_rel_m2=cap,
            sigma_matter_prescribed_m2=pi * rs**2 * (1.0 + a.matter_beta**-2),
            sigma_matter_Schwarzschild_geodesic_m2=pi * (0.5 * rs) ** 2 * xc**2 * (3.0 + disc) * (1.0 + disc) / (8.0 * a.matter_beta**2),
            alpha_SEM_steps_kg3_s=coefficient(m, "SEM_steps"),
            alpha_SEM_smooth_kg3_s=coefficient(m, "SEM_smooth"),
            lifetime_SEM_steps_s=lifetime(m, "SEM_steps"),
            lifetime_SB_s=lifetime(m, "surface_SB"),
            lifetime_CW_to_hot_SEM_s=lifetime(m, "CW_to_SEM"),
            power_SEM_steps_W=power,
            Thomson_Eddington_power_W=l_edd_thomson,
            super_Eddington_ratio=power / l_edd_thomson,
            thermal_feed_equivalent_kg_s=power / c**2,
            incident_flux_W_m2=flux,
            fully_absorbed_pressure_Pa=flux / c,
            one_face_black_equilibrium_K=(flux / sigma) ** 0.25,
            ideal_absorbed_feed_irradiance_W_m2=power / cap,
            required_force_at_point2g_N=0.2 * g * m,
            ideal_direct_photon_thrust_N=power / c,
            **beam_depths(m, d, a.transport_cut_rs, a.beam_energy_factor),
        )
        if 0.06 <= TG / m <= 100.0:
            row["alpha_CW_kg3_s"] = coefficient(m, "CW")
            row["CW_lambda_u_per_s"] = growth(m, "CW")
        rows.append(row)

    one_sec = {}
    for model in ("surface_SB", "SEM_steps", "SEM_smooth"):
        m = brentq(lambda mass, mod=model: lifetime(mass, mod) - 1.0, 1e4, 1e7)
        one_sec[model] = dict(
            mass_kg=m,
            mass_tonnes=m / 1000.0,
            remaining_energy_J=m * c * c,
            lifetime_of_228_tonnes_s=lifetime(228000.0, model),
            forward_ODE=evaporation_arc(m, model),
        )
    assert abs(one_sec["surface_SB"]["mass_tonnes"] - 228.232) < 0.01
    assert abs(one_sec["SEM_steps"]["mass_tonnes"] - 1338.866) < 0.01

    controls = dict(
        model="SEM_smooth",
        round_trip_s=delay,
        trim_kg_s=rate(a.m0),
        max_kg_s=umax,
        linear=margins(a.m0, k, delay),
        trim_queue=recoverability(a.m0, umax, delay, rate(a.m0)),
        empty_queue=recoverability(a.m0, umax, delay, 0.0),
        nonlinear_P_histories=[dde(a.m0, k, umax, delay, ratio) for ratio in (0.99, 1.01, 0.85, 0.825, 0.65)],
    )
    controls["scheduled_rescue"] = scheduled_rescue(a.m0, 0.825 * a.m0, rate(a.m0), umax, delay, controls["trim_queue"])
    blast_mass = 1e7 * 4.184e15 / c**2
    print(
        json.dumps(
            dict(
                inputs=vars(a),
                hawkings_knot_audit=hawkings_knot_audit,
                one_second=one_sec,
                feed_control=controls,
                mass_sweep=rows,
                full_shell_area_at_standoff_m2=4.0 * pi * d * d,
                duration_emitting_forum_final_energy_SEM_s=lifetime(blast_mass, "SEM_steps"),
                forward_SEM_threshold_crossings=evaporation_arc(1e10, "SEM_steps"),
                forward_CW_to_hot_SEM=evaporation_arc(1e10, "CW_to_SEM"),
            ),
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
