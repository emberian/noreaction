"""Strong-field eccentric binary saddle geodesics, horizons, and tidal survival for OA Void Factories (Find 14).

Computes in SI units (with dimensionless orbital scale L = G (M_1 + M_2) / c^2):
1. Exact axisymmetric Brill-Lindquist common apparent horizon critical separations d_crit / L via
   Euclidean-arclength minimal-surface continuation (reproducing Thornburg's benchmark 0.76619743
   at q = 1 to 8 digits, plus q = 1/2, 1/10, 1/100).
2. Exact orthonormal 3-Ricci / electric Weyl tidal eigenvalues (b, b, -2b), Kretschmann scalar 48 b^2,
   and local Lyapunov stretching rate gamma = c * sqrt(2 b) at the inter-hole saddle.
3. Eccentric binary periapsis passages under both Paczynski-Wiita and conservative 1PN ADM Hamiltonians,
   moving-saddle tracking delta-v and fixed-site release windows, plus exact acoustic-wave ringdown
   tensile stress in injected factory rods.
"""
import argparse
import json
from math import cosh, pi, sinh, sqrt, tanh

import numpy as np
from scipy.constants import G, c
from scipy.integrate import quad, solve_bvp, solve_ivp
from scipy.optimize import brentq, minimize_scalar


def critical_surface(q, tol=2e-6, eps=2e-5):
    """Continue common minimal spheres by north-pole height above the smaller puncture."""
    masses = np.array([1.0, q]) / (1.0 + q)
    mesh = np.linspace(eps, 1.0 - eps, 91)

    def gradients(rho, z, d):
        psi, gr, gz = 1.0, 0.0, 0.0
        for mu, center in zip(masses, (0.0, d)):
            dz = z - center
            r = np.hypot(rho, dz)
            psi = psi + mu / (2.0 * r)
            gr = gr - mu * rho / (2.0 * r**3)
            gz = gz - mu * dz / (2.0 * r**3)
        return gr / psi, gz / psi

    def ode(_x, y, p):
        length, d = p
        rho, z, a = y
        gr, gz = gradients(rho, z, d)
        sn, cs = np.sin(a), np.cos(a)
        return length * np.array([cs, -sn, -sn / rho - 4.0 * (gr * sn + gz * cs)])

    cache = {}

    def surface(b):
        if b in cache:
            return cache[b]

        def ends(ya, yb, p):
            step, d = p[0] * eps, p[1]
            top = d + b
            kt = -2.0 * gradients(0.0, top, d)[1]
            kb = 2.0 * gradients(0.0, yb[1], d)[1]
            return np.array(
                [
                    ya[0] - step,
                    ya[1] - top + 0.5 * kt * step**2,
                    ya[2] - kt * step,
                    yb[0] - step,
                    yb[2] - pi + kb * step,
                ]
            )

        if cache:
            prev = cache[min(cache, key=lambda x: abs(x - b))]
            guess, p = prev.sol(mesh), prev.p
        else:
            angle = pi * mesh
            guess = np.array([0.5 * np.sin(angle), 0.5 * np.cos(angle), angle])
            p = (0.5 * pi, 0.0)
        sol = solve_bvp(ode, ends, mesh, guess, p=p, tol=tol, max_nodes=6000)
        if not sol.success or not (sol.y[1, -1] < 0.0 and sol.p[0] > 0.0):
            raise RuntimeError(f"Common surface continuation failed at b={b}: {sol.message}")
        cache[b] = sol
        return sol

    b = 0.5
    previous_d = surface(b).p[1]
    older_b = b
    for _ in range(250):
        next_b = 0.91 * b
        d = surface(next_b).p[1]
        if d < previous_d:
            break
        older_b, b, previous_d = b, next_b, d
    else:
        raise RuntimeError("Did not bracket the turning point of common surfaces.")

    peak = minimize_scalar(
        lambda v: -surface(v).p[1],
        bounds=(next_b, older_b),
        method="bounded",
        options={"xatol": 2e-10},
    )
    sol = surface(peak.x)
    d = float(sol.p[1])
    t = np.linspace(eps, 1.0 - eps, 2001)
    rho, z, _a = sol.sol(t)
    psi = 1.0 + masses[0] / (2.0 * np.hypot(rho, z)) + masses[1] / (2.0 * np.hypot(rho, z - d))
    area = float(2.0 * pi * sol.p[0] * np.trapezoid(rho * psi**4, t))
    return dict(
        d_over_total_mass=d,
        north_tip_clearance=float(peak.x),
        area_over_L2=area,
        max_collocation_residual=float(max(sol.rms_residuals)),
        nodes=int(sol.x.size),
    )


def saddle(frac, d, length):
    """Exact orthonormal curvature and Weyl tidal eigenvalues at the Brill-Lindquist saddle."""
    r1 = d * sqrt(frac) / (sqrt(frac) + sqrt(1.0 - frac))
    r2 = d - r1
    psi = 1.0 + frac / (2.0 * r1) + (1.0 - frac) / (2.0 * r2)
    b = (frac / r1**3 + (1.0 - frac) / r2**3) / psi**5 / length**2
    ricci = np.array([b, b, -2.0 * b])
    return dict(
        d_m=d * length,
        z_from_M1_m=r1 * length,
        psi=psi,
        Ricci3_and_electric_Weyl_xyz_per_m2=ricci.tolist(),
        sectional_curvatures_xy_yz_zx_per_m2=[2.0 * b, -b, -b],
        relative_acceleration_xyz_per_s2=(-c**2 * ricci).tolist(),
        magnetic_Weyl_norm_per_m2=0.0,
        Kretschmann_per_m4=48.0 * b * b,
        instantaneous_axial_rate_per_s=c * sqrt(2.0 * b),
    )


def moving_pw_pass(orbit_solution, frac, j, length, unit):
    other = 1.0 - frac
    weight = sqrt(frac) / (sqrt(frac) + sqrt(other))
    slope = weight - other
    band_end = float(orbit_solution.t_events[0][0])

    def kinematics(t):
        r, pr, phi = orbit_solution.sol(abs(t))
        if t < 0.0:
            pr, phi = -pr, -phi
        n = np.array([np.cos(phi), np.sin(phi)])
        tangent = np.array([-n[1], n[0]])
        r1 = 2.0 * frac + weight * (r - 2.0)
        offset = r1 - other * r
        omega = j / r**2
        rdd = j * j / r**3 - 1.0 / (r - 2.0) ** 2
        position = offset * n
        vel = slope * pr * n + offset * omega * tangent
        acc = (slope * rdd - offset * omega**2) * n + 2.0 * pr * omega * (slope - offset / r) * tangent
        return r, n, r1, position, vel, acc

    _r, _n, r1, site, velocity, acc = kinematics(0.0)

    def miss(t):
        return float(np.linalg.norm(kinematics(t)[3] - site) * length - unit.tube)

    samples = np.linspace(0.0, band_end, 101)
    bracket = next(((lo, hi) for lo, hi in zip(samples, samples[1:]) if miss(hi) >= 0.0), None)
    window = float(brentq(miss, *bracket)) if bracket else band_end

    def free(t, state):
        r, n, *_ = kinematics(t)
        acceleration = np.zeros(2)
        for mu, center in ((frac, -other * r * n), (other, frac * r * n)):
            dr = state[:2] - center
            radius = max(float(np.linalg.norm(dr)), 2.1 * mu)
            acceleration -= mu * dr / (radius * (radius - 2.0 * mu) ** 2)
        return np.r_[state[2:], acceleration]

    def approach(mu, fractional_position):
        def event(t, state):
            r, n, *_ = kinematics(t)
            return float(np.linalg.norm(state[:2] - fractional_position * r * n) - 2.1 * mu)

        event.terminal = True
        event.direction = -1
        return event

    trajectory = solve_ivp(
        free,
        (0.0, band_end),
        np.r_[site, velocity],
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
        events=(approach(frac, -other), approach(other, frac)),
    )
    if not trajectory.success:
        raise RuntimeError(trajectory.message)
    r0 = float(orbit_solution.sol(0.0)[0])
    axial = (2.0 * frac / (r1 - 2.0 * frac) ** 3 + 2.0 * other / (r0 - r1 - 2.0 * other) ** 3) * (c / length) ** 2
    stress = float(unit.density * unit.unit_length**2 * axial / 8.0)
    follow_dv = 2.0 * c * quad(lambda t: float(np.linalg.norm(kinematics(t)[-1])), 0.0, band_end)[0]
    cutoff = next((i + 1 for i, events in enumerate(trajectory.t_events) if len(events)), None)
    miss_end = float(length * np.linalg.norm(trajectory.y[:2, -1] - kinematics(trajectory.t[-1])[3]))
    return dict(
        fixed_site_full_window_s=2.0 * window * length / c,
        survives_quasistatic_axial_stress=bool(stress <= unit.strength),
        strength_gated_window_for_entire_pass_s=(2.0 * window * length / c if stress <= unit.strength else 0.0),
        peak_axial_tensile_stress_Pa=stress,
        peri_velocity_match_from_rest_m_s=float(np.linalg.norm(velocity) * c),
        peri_required_tracking_acceleration_m_s2=float(np.linalg.norm(acc) * c * c / length),
        integrated_tracking_delta_v_across_band_m_s=follow_dv,
        ballistic_reached_1p05_Rs_of_body=cutoff,
        ballistic_integrated_s=float(trajectory.t[-1] * length / c),
        ballistic_miss_at_end_of_integration_m=miss_end,
        ballistic_miss_from_saddle_at_band_exit_m=miss_end if cutoff is None else None,
    )


def orbit(model, frac, rp, ecc, band, length, unit):
    eta = frac * (1.0 - frac)
    ra = rp * (1.0 + ecc) / (1.0 - ecc)

    def energy(r, p, j):
        p2 = p * p + (j / r) ** 2
        if model == "PW":
            return 0.5 * p2 - 1.0 / (r - 2.0)
        return 0.5 * p2 - 1.0 / r + (3.0 * eta - 1.0) * p2**2 / 8.0 - ((3.0 + eta) * p2 + eta * p * p) / (2.0 * r) + 0.5 / r**2

    def difference(j):
        return energy(rp, 0.0, j) - energy(ra, 0.0, j)

    vals = np.linspace(0.0, 4.0 * sqrt(rp * (1.0 + ecc)), 121)
    bracket = next(((a, b) for a, b in zip(vals, vals[1:]) if difference(a) * difference(b) < 0.0), None)
    if bracket is None:
        raise ValueError("No low-momentum orbit with the requested apsides.")
    j = brentq(difference, *bracket)

    def rhs(_t, state):
        r, p, _phi = state
        j2 = (j / r) ** 2
        if model == "PW":
            return [p, j2 / r - 1.0 / (r - 2.0) ** 2, j / r**2]
        p2 = p * p + j2
        f = 1.0 + 0.5 * (3.0 * eta - 1.0) * p2 - (3.0 + eta) / r
        dp = j2 * f / r - 1.0 / r**2 - ((3.0 + eta) * p2 + eta * p * p) / (2.0 * r * r) + 1.0 / r**3
        return [p * (f - eta / r), dp, j / r**2 * f]

    if rhs(0.0, [rp, 0.0, 0.0])[1] <= 0.0:
        raise ValueError("Selected turning point is not an outward periapsis.")

    def exit_band(_t, y):
        return y[0] - rp * (1.0 + band)

    def apoapsis(_t, y):
        return y[1]

    apoapsis.terminal, apoapsis.direction = True, -1
    sol = solve_ivp(
        rhs,
        (0.0, 4.0 * pi * ra**1.5),
        (rp, 0.0, 0.0),
        events=(exit_band, apoapsis),
        method="DOP853",
        rtol=2e-11,
        atol=1e-12,
        dense_output=True,
    )
    if not sol.success or any(len(v) != 1 for v in sol.t_events):
        raise RuntimeError(f"No requested orbital crossing for {model}")
    drift = float(max(abs(energy(sol.y[0], sol.y[1], j) - energy(rp, 0.0, j))))
    assert drift < 1e-12
    result = dict(
        model=model,
        rp_over_L=rp,
        ra_over_L=float(sol.y[0, -1]),
        target_ra_over_L=ra,
        peri_v_over_c=float(rp * rhs(0.0, [rp, 0.0, 0.0])[2]),
        peri_expansion_parameter=1.0 / rp,
        peri_band_full_width_s=float(2.0 * sol.t_events[0][0] * length / c),
        radial_period_s=float(2.0 * sol.t[-1] * length / c),
        apsidal_advance_rad=float(2.0 * sol.y[2, -1] - 2.0 * pi),
        max_specific_energy_drift_over_c2=drift,
    )
    if model == "PW":
        result["moving_saddle_pass"] = moving_pw_pass(sol, frac, j, length, unit)
    return result


def injection(curvature, args):
    gamma = curvature["instantaneous_axial_rate_per_s"]
    tidal_stress = args.density * gamma**2 * args.unit_length**2 / 8.0
    t = args.dwell
    acoustic_time = args.unit_length / args.sound_speed
    effective = min(t, acoustic_time)
    modulus = args.density * args.sound_speed**2
    peak_pulse_stress = modulus * gamma**2 * effective * (2.0 * acoustic_time - effective) / 4.0
    during = modulus * gamma**2 * (0.5 * effective**2 - max(0.0, effective - 0.5 * acoustic_time) ** 2)
    if gamma * t > 600.0:
        raise ValueError("Dwell exceeds 600 local exponential times; frozen-field model unusable.")
    tube, speed, err = args.tube, args.mistiming_speed, args.aim_error
    half_window = tube / (speed * cosh(gamma * t))
    if abs(err) > tube:
        raise ValueError("Initial axial error is already outside the specified tube.")
    dv = max(0.0, gamma * (abs(err) * cosh(gamma * t) - tube) / sinh(gamma * t))
    dv_in = gamma * abs(err) / tanh(gamma * t)
    dv_out = gamma * abs(err) / sinh(gamma * t)
    sol = solve_ivp(
        lambda _t, y: [y[1], gamma**2 * y[0]],
        (0.0, t),
        [err, -np.sign(err) * dv_in],
        rtol=1e-11,
        atol=1e-15,
        method="DOP853",
    )
    return dict(
        axial_tensile_stress_Pa=tidal_stress,
        survives_axial_tide=bool(tidal_stress <= args.strength),
        max_rod_length_m=sqrt(8.0 * args.strength / args.density) / gamma,
        gamma_times_dwell=gamma * t,
        uncorrected_full_timing_window_s=2.0 * half_window,
        strength_gated_full_timing_window_s=2.0 * half_window if tidal_stress <= args.strength else 0.0,
        rectangular_pulse_rod=dict(
            acoustic_crossing_s=acoustic_time,
            peak_stress_before_exit_Pa=during,
            peak_including_ringdown_Pa=peak_pulse_stress,
            survives_including_ringdown=bool(peak_pulse_stress <= args.strength),
            strength_gated_full_window_s=2.0 * half_window if peak_pulse_stress <= args.strength else 0.0,
        ),
        min_entry_impulse_for_tube_m_s=dv,
        two_impulse_rendezvous_m_s=dv_in + dv_out,
        rendezvous_terminal_position_residual_m=abs(float(sol.y[0, -1])),
        terminal_speed_before_braking_m_s=abs(float(sol.y[1, -1])),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name, val in dict(
        m1=5.9722e25,
        m2=2.9861e25,
        rp=14.0,
        ecc=0.5,
        band=0.02,
        strength=1e9,
        density=3000.0,
        sound_speed=5e3,
        unit_length=1e-3,
        dwell=1e-11,
        tube=1e-5,
        mistiming_speed=1e4,
        aim_error=5e-6,
    ).items():
        p.add_argument("--" + name.replace("_", "-"), type=float, default=val)
    a = p.parse_args()
    if (
        min(v for k, v in vars(a).items() if k != "aim_error") <= 0.0
        or a.sound_speed >= c
        or a.mistiming_speed >= c
        or a.ecc >= 1.0
        or a.rp <= 2.0
        or a.band >= 2.0 * a.ecc / (1.0 - a.ecc)
    ):
        p.error("Use positive scales, subluminal input speeds, rp>2, 0<ecc<1 and a band inside apoapsis.")

    total = a.m1 + a.m2
    frac = a.m1 / total
    length = G * total / c**2
    results = {}
    q_user = min(a.m1, a.m2) / max(a.m1, a.m2)
    for q in sorted({1.0, q_user, 0.1, 0.01}, reverse=True):
        coarse = critical_surface(q)
        fine = critical_surface(q, 2e-8, 5e-6)
        fine["refinement_change_d_over_L"] = abs(fine["d_over_total_mass"] - coarse["d_over_total_mass"])
        results[f"{q:.6g}"] = fine
    assert abs(results["1"]["d_over_total_mass"] - 0.76619743) < 1e-6

    d = results[f"{q_user:.6g}"]["d_over_total_mass"]
    data = [saddle(frac, d * (1.0 + offset), length) for offset in (0.1, 0.01, 0.0001, 0.0)]
    output = dict(
        inputs_SI_except_dimensionless_orbits=vars(a),
        total_mass_length_m=length,
        BL_common_horizon_folds=results,
        BL_saddle_approach=data,
        frozen_BL_local_injection_at_limit=injection(data[-1], a),
        eccentric_orbits=[orbit(k, frac, a.rp, a.ecc, a.band, length, a) for k in ("PW", "1PN_ADM")],
    )
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
