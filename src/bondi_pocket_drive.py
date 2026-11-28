"""Time-symmetric negative ADM pockets. SI inputs, dimensionless isotropic radius x=r/R_ext.

python src/bondi_pocket_drive.py --help
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from math import atanh, cos, cosh, pi, sin, sinh, sqrt


def shell_radius(throat, exterior, h):
    """Optimal areal radius at which to change the Schwarzschild mass (h=M_hull/C)."""
    if not 0 < throat < exterior or h < 0:
        raise ValueError("require 0 < throat < exterior and h >= 0")
    if h * (exterior - throat) <= exterior * throat:
        return exterior
    return h * throat / (h - throat)


def infimum(throat, exterior, h):
    """Sharp infimum divided by C, in length units."""
    x = shell_radius(throat, exterior, h)
    return 2 * (throat + h) / ((1 + h / x) ** 0.5 + (1 - throat / x) ** 0.5)


def positive_infimum(interior, throat):
    """Sharp positive proper mass divided by C, jointly sharp with infimum()."""
    if not 0 < throat < interior:
        raise ValueError("require 0 < throat < interior")
    return 2 * interior * (1 + (1 - throat / interior) ** 0.5)


@dataclass
class Layer:
    name: str
    width: object  # dx/dparameter in magnitude, 0 <= parameter <= 1
    geometry: object  # x, B, v, dv/d(ell/e), density weight, lapse, its two proper derivatives


def smooth_shell(s, eps, left, intercept, jump, q=None):
    """Round the crossing of two lines in f=x psi, preserving both exterior lines."""
    width = 2 * eps * s
    start = s - width / 2

    def geometry(u):
        x = start + width * u
        f = left * x + intercept + jump * width * u**3 * (1 - u / 2)
        df = left + jump * u**2 * (3 - 2 * u)
        ddf = jump * 6 * u * (1 - u) / width
        B = (f / x) ** 2
        v = 2 * x * df / f - 1
        # v_l = (1-v^2)/(2R) + 2x f''/(B f)
        angular = (
            4
            * x
            * df
            * (intercept + jump * width * u**3 * (1 - u / 2) - x * jump * u**2 * (3 - 2 * u))
            / f**2
        )
        dv = angular / (2 * x * B) + 2 * x * ddf / (B * f)
        density = -4 * x * x * ddf / f
        A, Al, All = 1, 0, 0
        if q is not None:
            step = u**3 * (10 + u * (-15 + 6 * u))
            dstep = 30 * u**2 * (1 - u) ** 2 / width
            ddstep = 60 * u * (1 - u) * (1 - 2 * u) / width**2
            tail = 2 * q / (x - q)
            A = 1 + tail * step
            Ax = tail * (dstep - step / (x - q))
            Axx = tail * (ddstep - 2 * dstep / (x - q) + 2 * step / (x - q) ** 2)
            Al = Ax / B
            All = (Axx - Ax * (v - 1) / x) / B**2
        return x, B, v, dv, density, A, Al, All, angular

    return Layer("mass shell", width, geometry)


def vdb_layer(d, a, alpha, wstart, span, eased):
    """Eq. 12 with a short reparametrization at its inner join to the flat ball."""

    def geometry(u):
        w = wstart + span * u
        x = d * (2 - w)
        if eased:
            complement = span * (1 - u) ** 2 * (1 + u + u * u)
            y = 1 - complement
            yp = (1 - u) * (1 + u + 4 * u * u)
            ypp = 6 * u * (1 - 2 * u) / span
        else:
            y, complement, yp, ypp = w, 1 - w, 1, 0
        P = y**79 * (1 + 79 * complement)
        Py = 6320 * y**78 * complement
        Pyy = 6320 * y**77 * (78 - 79 * y)
        B = a * a * (1 + alpha * P)
        Bx = -a * a * alpha * Py * yp / d
        Bxx = a * a * alpha * (Pyy * yp**2 + Py * ypp) / d**2
        b = Bx / B
        v = 1 + x * b
        dv = (b + x * (Bxx / B - b * b)) / B
        angular = -x * b * (2 + x * b)
        return x, B, v, dv, angular - 2 * x * B * dv, 1, 0, 0, angular

    return Layer("VDB collar" if eased else "VDB polynomial", d * span, geometry)


@dataclass
class Pocket:
    layers: list
    floor: object
    flat_length: object
    gap_length: object
    bridge_nec: object
    bridge_peak: object
    exterior_peak: object
    re: object
    q: object
    throat_x: object
    bridge: tuple


def make_pocket(kind, h, t, I, eps, num, root=None, log=None):
    """Use R_ext=1. The example places the entire outer shell before the matching sphere."""
    one = num(1)
    root = root or (lambda x: x.sqrt())
    log = log or (lambda x: x.log())
    q = h / 4
    re = ((one + root(1 + h)) / 2) ** 2
    target = shell_radius(t, one, h) if kind == "optimal" else one
    crossing = ((root(target) + root(target + h)) / 2) ** 2
    # Leave an exterior vacuum collar. Shrinking eps recovers the limiting target.
    s = crossing / (1 + 2 * eps)
    upper = s * (1 + eps)
    lower = s * (1 - eps)
    if kind == "optimal":
        disc = (s - q) ** 2 - s * t
        if not disc > 0:
            raise ValueError("reduce shell width to leave space above the throat")
        a = (s - q + root(disc)) / (2 * s)
        b = t / (4 * a)
    else:
        a, b = 1 - q / s, num(0)
    if not lower > q or not a > 0:
        raise ValueError("shell intersects the isotropic zero")
    outer = smooth_shell(s, eps, a, b, 1 - a, q)

    # Integral of (a+b/x)^2 along each harmonic interval.
    def length(a, b, l, r):
        return a * a * (r - l) + 2 * a * b * log(r / l) + b * b * (1 / l - 1 / r)

    gap = length(one, -q, upper, re)
    if kind == "optimal":
        I0 = I / (1 - eps)
        u = (2 * b / (root(I0) + root(I0 - t))) ** 2
        k = a + b / u
        inner = smooth_shell(u, eps, k, num(0), a - k)
        li = u * (1 + eps)
        if not (li < b / a < lower and I * (1 - eps) / (1 + eps) > t):
            raise ValueError("the rounded shells must lie on opposite sides of the throat")
        gap += length(a, b, li, lower)
        radial = t * log(lower / li)
        peak = 6 / t**4
        layers = [inner, outer]
        throat_x = b / a
    elif kind == "vdb":
        d = one / 4
        alpha = I / (d * a * a) - 1
        split = one / 1024
        layers = [
            vdb_layer(d, a, alpha, num(0), 1 - split, False),
            vdb_layer(d, a, alpha, 1 - split, split, True),
            outer,
        ]
        gap += a * a * (lower - 2 * d)
        radial, peak, throat_x = num(0), num(0), None
    else:
        raise ValueError(kind)
    return Pocket(
        layers,
        a,
        I,
        gap,
        radial,
        peak,
        12 * h * h / (upper * (1 - q / upper) ** 2) ** 6,
        re,
        q,
        throat_x,
        (a, b),
    )


def quantities(layer, u):
    x, B, v, dv, density, A, Al, All, angular = layer.geometry(u)
    R = x * B
    k0, k1, k2, k3 = All / A, v * Al / (R * A), dv / R, angular / R**2
    weight = B * layer.width
    return (
        weight * density,
        weight * 2 * R**2 * (k1 - k2),
        weight * (angular + R**2 * (k0 + k1 - k2)),
        4 * (k0 * k0 + 2 * k1 * k1 + 2 * k2 * k2 + k3 * k3),
        weight,
    )


def certified_parts(layer, index, integral, arb, clip_depth=42):
    """Prove signs on interval boxes. Integrate sign-definite runs analytically with Arb."""
    runs = []
    uncertain = arb(0)

    def visit(l, r, depth):
        nonlocal uncertain
        box = arb((l + r) / 2, (r - l) / 2)
        v = quantities(layer, box)[index]
        if v >= 0:
            return
        if v <= 0:
            if runs and runs[-1][1] == l:
                runs[-1] = (runs[-1][0], r)
            else:
                runs.append((l, r))
        elif v.is_finite() and (depth >= clip_depth or abs(v).upper() < 1e-13):
            uncertain += (r - l) * v.neg().max(0)
        else:
            if depth > 50:
                raise ArithmeticError("unresolved pole in a real interval")
            mid = (l + r) / 2
            visit(l, mid, depth + 1)
            visit(mid, r, depth + 1)

    visit(0.0, 1.0, 0)
    return uncertain - sum((integral(layer, index, l, r) for l, r in runs), arb(0))


def certified_peak(layer, arb, seed):
    """Branch and bound on a compact interval, including both endpoints."""
    best = seed.lower()
    upper = best
    todo = [(0.0, 1.0)]
    while todo:
        l, r = todo.pop()
        mid = (l + r) / 2
        best = best.max(quantities(layer, arb(mid))[3].lower())
        v = quantities(layer, arb(mid, (r - l) / 2))[3]
        if v.is_finite() and v.upper() <= best * (1 + 1 / 4096):
            upper = upper.max(v.upper())
        else:
            if mid in (l, r):
                raise ArithmeticError("peak enclosure exhausted subdivision")
            todo.extend([(l, mid), (mid, r)])
    return best.union(upper.max(best))


def arb_integral(layer, i, l=0, r=1, integrands=quantities):
    from flint import acb, arb

    # All analytic continuations here are rational functions or polynomials.
    value = acb.integral(
        lambda z, _: integrands(layer, z)[i], l, r, rel_tol=arb("1e-17"), abs_tol=arb("1e-20")
    )
    if not value.is_finite() or not value.imag.contains(0):
        raise ArithmeticError("quadrature failed on " + layer.name)
    return value.real


def inverse_radius(p, target):
    """Certified x(ell/e), including the center, the neck and the exterior collar."""
    from flint import arb

    zero, one = arb(0), arb(1)
    intervals = []
    for layer in p.layers:
        start = layer.geometry(zero)[0]
        end = layer.geometry(one)[0]
        forward = start < end

        def part(u, layer=layer, forward=forward):
            return arb_integral(layer, 4, 0, u) if forward else arb_integral(layer, 4, 1 - u, 1)

        intervals.append((start.min(end), start.max(end), part))
    intervals.sort(key=lambda i: float(i[0]))
    first = intervals[0][0]
    k2 = p.flat_length / first
    if target < 0:
        raise ValueError("proper distance must be nonnegative")
    if target <= p.flat_length:
        return target / k2
    # Supply exact primitives in each intervening harmonic region.
    pieces = []
    for i, (lo, hi, part) in enumerate(intervals):
        pieces.append((lo, hi, part))
        end = intervals[i + 1][0] if i + 1 < len(intervals) else p.re
        if end > hi:
            a, b = (one, -p.q) if i + 1 == len(intervals) else p.bridge

            def gap(u, l=hi, r=end, a=a, b=b):
                dx = (r - l) * u
                return a * a * dx + 2 * a * b * (1 + dx / l).log() + b * b * dx / (l * (l + dx))

            pieces.append((hi, end, gap))
    length = p.flat_length
    for lo, hi, part in pieces:
        next_length = length + part(one)
        if next_length < target:
            length = next_length
            continue
        # A length uncertainty d bounds the inverse uncertainty by d / min(psi)^2.
        if next_length.overlaps(target):
            return hi + arb(0, abs(target - next_length).upper() / p.floor**2)
        left, right = zero, one
        for _ in range(106):
            mid = (left + right) / 2
            difference = length + part(mid) - target
            if difference > 0:
                right = mid
            elif difference < 0:
                left = mid
            else:
                x = lo + (hi - lo) * mid
                bracket = (lo + (hi - lo) * left).union(lo + (hi - lo) * right)
                return bracket.intersection(x + arb(0, abs(difference).upper() / p.floor**2))
        return (lo + (hi - lo) * left).union(lo + (hi - lo) * right)
    raise ValueError("requested length outside the finite chart")


def turning_parameter(layer, ball):
    """Isolate the unique zero of v on a layer, checking uniqueness in Arb mode."""
    if not ball:
        from scipy.optimize import brentq

        return brentq(lambda u: float(layer.geometry(u)[2]), 0, 1, xtol=1e-15)

    from flint import arb

    left, right = arb(0), arb(1)
    sign = 1 if layer.geometry(left)[2] > 0 else -1
    assert sign * layer.geometry(left)[2] > 0 and sign * layer.geometry(right)[2] < 0
    # Exclude unobserved pairs of roots. On boxes that could contain zero,
    # certify that every root crosses in the required direction.
    forward = layer.geometry(right)[0] > layer.geometry(left)[0]
    todo = [(left, right)]
    while todo:
        lo, hi = todo.pop()
        _, _, v, dv, *_ = layer.geometry(lo.union(hi))
        if v > 0 or v < 0 or (sign if forward else -sign) * dv < 0:
            continue
        if hi - lo < arb("1e-25"):
            raise ArithmeticError("unresolved turning sphere")
        mid = (lo + hi) / 2
        todo.extend(((lo, mid), (mid, hi)))
    for _ in range(110):
        mid = (left + right) / 2
        value = sign * layer.geometry(mid)[2]
        if value > 0:
            left = mid
        elif value < 0:
            right = mid
        else:
            break
    return left.union(right)


def affine_integrands(layer, u):
    x, B, v, dv, _, A, Al, *_ = layer.geometry(u)
    R = x * B
    weight = B * layer.width
    return (weight * A, weight / A * (v / R) ** 2, weight / (A * R) * (v * Al / A - dv))


def affine_segment(kind, p, e, G, ball):
    """Affine length, optical square and independent Einstein-tensor integral."""
    if ball:
        from flint import arb

        def integrate(layer, i, l, r):
            return arb_integral(layer, i, l, r, affine_integrands)

        pi_value, log = arb.pi(), arb.log
    else:
        import mpmath as mp
        from scipy.integrate import quad

        def integrate(layer, i, l, r):
            return quad(
                lambda u: float(affine_integrands(layer, mp.mpf(u))[i]),
                l,
                r,
                epsabs=1e-24,
                epsrel=3e-12,
                limit=200,
            )[0]

        pi_value, log = mp.pi, mp.log

    cap = p.layers[0 if kind == "optimal" else 1]
    ub = turning_parameter(cap, ball)
    x, B, *_ = cap.geometry(ub)
    radius_b = x * B
    if kind == "optimal":
        pieces = [(cap, ub, 1)]
        a, b = p.bridge
        l, r = cap.geometry(1)[0], p.throat_x
        radius_t = 4 * a * b
        # Vacuum-density bridge with A=1. y=1/(a*x+b) in both primitives.
        length = a * a * (r - l) + 2 * a * b * log(r / l) + b * b * (1 / l - 1 / r)

        def optical_primitive(x):
            y = 1 / (a * x + b)
            return -y * (1 - 2 * b * y + 4 * (b * y) ** 2 / 3) / a

        def stress_primitive(x):
            # Integrate -(dv/dx)/R = -2ab*x/(ax+b)^4 on this bridge.
            y = 1 / (a * x + b)
            return (b / a) * y**2 * (1 - 2 * b * y / 3)

        optical = optical_primitive(r) - optical_primitive(l)
        curvature = stress_primitive(r) - stress_primitive(l)
    else:
        poly = p.layers[0]
        ut = turning_parameter(poly, ball)
        x, B, *_ = poly.geometry(ut)
        radius_t = x * B
        pieces = [(poly, ut, 1), (cap, 0, ub)]
        length = optical = curvature = 0

    for layer, lo, hi in pieces:
        length += integrate(layer, 0, lo, hi)
        optical += integrate(layer, 1, lo, hi)
        curvature += integrate(layer, 2, lo, hi)
    factor = 299792458**4 / (4 * pi_value * G * e)
    deficit = -factor * optical
    upper = -factor * log(radius_b / radius_t) ** 2 / length
    assert deficit < upper < 0
    if ball:
        assert (curvature + optical).contains(0)
    else:
        assert abs(curvature / optical + 1) < 1e-7
    return dict(
        areal_equator_m=e * radius_b,
        areal_throat_m=e * radius_t,
        affine_length_m=e * length,
        affine_Tkk_J_m2=deficit,
        affine_bound_J_m2=upper,
    )


def certify(kind, mass):
    from flint import arb, ctx

    ctx.prec = 160
    C = arb(299792458) ** 2 / (2 * arb("6.67430e-11"))
    e = arb("1e-12")
    unit = C * e
    h = mass / unit
    p = make_pocket(kind, h, arb(1) / 2, 50 / e, arb(1) / 1024, arb)
    negative = arb(0)
    total = arb(0)
    radial, tangential = p.bridge_nec, arb(0)
    length = p.flat_length + p.gap_length
    peak = p.bridge_peak.max(p.exterior_peak)
    for layer in p.layers:
        total += arb_integral(layer, 0)
        # In each rounded affine join f'' has one known sign.
        if layer.name == "mass shell":
            if layer is p.layers[-1]:
                negative -= arb_integral(layer, 0)
        else:
            negative += certified_parts(layer, 0, arb_integral, arb)
        radial += certified_parts(layer, 1, arb_integral, arb)
        tangential += certified_parts(layer, 2, arb_integral, arb)
        peak = certified_peak(layer, arb, peak.lower()).max(peak)
        length += arb_integral(layer, 4)
    v = (p.re + p.q) / (p.re - p.q)
    adm = unit * (1 - v * v)
    assert adm.contains(-mass) and p.floor > 0 and p.re > p.q
    ray = affine_segment(kind, p, e, arb("6.67430e-11"), True)
    throat = ray["areal_throat_m"] / e
    bound = unit * infimum(throat, arb(1), h)
    pos_bound = unit * positive_infimum(50 / e, throat)
    excess = (total + 2 * negative) * unit / (pos_bound + bound) - 1
    assert negative * unit > bound
    assert (negative + total) * unit > pos_bound
    if kind == "optimal":
        assert negative * unit < bound * arb("1.005")
        assert 0 < excess < arb("0.002")
    return dict(
        adm_kg=adm,
        negative_kg=negative * unit,
        positive_kg=(negative + total) * unit,
        radial_nec_kg=radial * unit,
        transverse_nec_kg=tangential * unit,
        peak_K_m4=peak / e**4,
        ell_ext_m=length * e,
        r_iso_ext_m=p.re * e,
        **ray,
        sharp_infimum_kg=bound,
        positive_infimum_kg=pos_bound,
        total_infimum_kg=pos_bound + bound,
        total_mass_excess_percent=100 * excess,
        psi_lower_bound=p.floor,
        r_iso_at_50p5m=e * inverse_radius(p, arb("50.5") / e),
    )


def preview(kind, mass):
    """Independent real quadrature. Extremum/root searches in this mode are estimates."""
    import mpmath as mp
    from scipy.integrate import quad
    from scipy.optimize import brentq, minimize_scalar

    with mp.workdps(55):
        e = mp.mpf("1e-12")
        unit = mp.mpf(299792458) ** 2 * e / (2 * mp.mpf("6.67430e-11"))
        h = mass / unit
        p = make_pocket(kind, h, mp.mpf(".5"), 50 / e, mp.mpf(1) / 1024, mp.mpf, mp.sqrt, mp.log)
        negative = total = tangential = 0.0
        radial = float(p.bridge_nec)
        peak = float(max(p.bridge_peak, p.exterior_peak))
        length = float(p.flat_length + p.gap_length)
        grid = sorted(
            {i / 128 for i in range(129)} | {f for j in range(4, 48) for f in (2.0**-j, 1 - 2.0**-j)}
        )
        for layer in p.layers:

            def values(t):
                return [float(y) for y in quantities(layer, mp.mpf(t))]

            samples = [values(x) for x in grid]

            def integrate(i, negative_only=False):
                roots = [
                    brentq(lambda t: values(t)[i], l, r)
                    for l, r, vl, vr in zip(grid, grid[1:], samples, samples[1:])
                    if vl[i] * vr[i] < 0
                ]

                def f(t):
                    y = values(t)[i]
                    return max(0, -y) if negative_only else y

                return quad(f, 0, 1, points=roots, epsabs=1e-20, epsrel=1e-10, limit=300)[0]

            total += integrate(0)
            negative += integrate(0, True)
            radial += integrate(1, True)
            tangential += integrate(2, True)
            length += integrate(4)
            peak = max(peak, max(y[3] for y in samples))
            for j in range(1, len(grid) - 1):
                if samples[j - 1][3] < samples[j][3] >= samples[j + 1][3]:
                    opt = minimize_scalar(
                        lambda t: -values(t)[3], method="bounded", bounds=(grid[j - 1], grid[j + 1])
                    )
                    peak = max(peak, -opt.fun)
        v = (p.re + p.q) / (p.re - p.q)
        ray = affine_segment(kind, p, e, mp.mpf("6.67430e-11"), False)
        throat = ray["areal_throat_m"] / e
        lower = unit * (positive_infimum(50/e, throat) + infimum(throat, 1, h))
        return dict(
            adm_kg=unit * (1 - v * v),
            negative_kg=negative * unit,
            positive_kg=(negative + total) * unit,
            radial_nec_kg=radial * unit,
            transverse_nec_kg=tangential * unit,
            peak_K_m4=peak / e**4,
            ell_ext_m=length * e,
            r_iso_ext_m=p.re * e,
            psi_lower_bound=p.floor,
            total_infimum_kg=lower,
            total_mass_excess_percent=100 * ((total + 2*negative)*unit/lower - 1),
            **ray,
        )


def bare_masses(H, core, kL, root):
    """Far-field monopole coefficients for prescribed local isolated masses."""
    difference = H - core
    y = 1 - kL * difference
    plus = 2 * H / (y + root(y * y + 4 * kL * H))
    return plus, plus - difference


def neutral_offset(H, kL, root, central=0):
    """Exact neutral branch, optionally with a third spherical energy source at midpoint."""
    bc = 2 * central / (1 + root(1 - 8 * kL * central))
    y = 1 + kL * bc
    bp = 2 * H / (y + root(y * y - 4 * kL * H))
    bm = -bp - bc
    return bm * (1 + kL * (bp + 2 * bc))


def binary_example(mass, separation=100, neutral=True):
    """Exact axisymmetric constraint solution with monopole normalization and tidal dressing.

    Check the full cylindrical Laplacian off-axis and integrate the volume monopoles.
    Distances are isotropic. A 1 m smooth hull includes its compensating internal energy.
    """
    import mpmath as mp

    with mp.workdps(88):
        k = mp.mpf("6.67430e-11") / (2 * 299792458**2)
        H, L = mp.mpf(mass), mp.mpf(separation)
        e, S = mp.mpf("1e-12"), mp.mpf(1)
        if L <= 4 * S:
            raise ValueError("example requires disjoint supports at L > 4 m")
        offset = neutral_offset(H, k / L, mp.sqrt) if neutral else -H
        bp, bm = bare_masses(H, offset, k / L, mp.sqrt)
        Ap, Am = 1 + k * bm / L, 1 + k * bp / L
        p = make_pocket(
            "optimal",
            -4 * k * offset / e,
            mp.mpf(".5"),
            50 / e,
            mp.mpf(1) / 1024,
            mp.mpf,
            mp.sqrt,
            mp.log,
        )
        bounds = [(g.geometry(0)[0], g.geometry(1)[0], g) for g in p.layers]
        inner_k = mp.sqrt(p.layers[0].geometry(0)[1])
        a, b = p.bridge

        def core(r):
            """Isolated psi, -Laplacian psi (m^-2)."""
            x = r / e
            if x < bounds[0][0]:
                return inner_k, 0
            for lo, hi, layer in bounds:
                if lo <= x <= hi:
                    _, B, _, _, d, *_ = layer.geometry((x - lo) / (hi - lo))
                    psi = mp.sqrt(B)
                    return psi, d * psi / (4 * r * r)
            if x < bounds[1][0]:
                return a + b / x, 0
            return 1 - p.q / x, 0

        def hull(r):
            x = r / S
            if x > 1:
                return 1 + k * H / r, 0
            return (
                1 + k * H * (15 - 10 * x * x + 3 * x**4) / (8 * S),
                15 * k * H * (1 - x * x) / (2 * S**3),
            )

        def fields(s, z):
            rm = mp.hypot(s, z + L / 2)
            rp = mp.hypot(s, z - L / 2)
            pm, sm = core(Am**2 * rm)
            pp, sp = hull(Ap**2 * rp)
            psi = 1 + Am * (pm - 1) + Ap * (pp - 1)
            # Prescribed density from isolated profiles and the companion potential.
            source = 0
            for norm, local, lap, other in ((Am, pm, sm, Ap * (pp - 1)), (Ap, pp, sp, Am * (pm - 1))):
                if lap:
                    density0 = lap / (4 * mp.pi * k * local**5)
                    tide = (1 + other - norm) / (norm * local)
                    source += 4 * mp.pi * k * density0 / (1 + tide) ** 5
            return psi, source

        tests = [(S / 3, L / 2 + S / 4), (L / 3, L / 5)]
        for lo, hi, _ in bounds:
            r = (lo + hi) * e / (2 * Am**2)
            tests.append((3 * r / 5, -L / 2 + 4 * r / 5))
        error = mp.mpf(0)
        for s, z in tests:
            psi, source = fields(s, z)
            fs = lambda x: fields(x, z)[0]
            fz = lambda x: fields(s, x)[0]
            terms = [mp.diff(fs, s, 2), mp.diff(fs, s) / s, mp.diff(fz, z, 2), source * psi**5]
            error = max(error, abs(sum(terms)) / max(abs(y) for y in terms))

        # Integrate psi^5 rho over each translated support. Radial symmetry of this
        # product permits an exact angular integration even though rho is axisymmetric.
        volume_minus = sum(
            mp.quad(
                lambda u: core(e * (lo + (hi - lo) * u))[1]
                * (e * (lo + (hi - lo) * u)) ** 2
                * (hi - lo)
                * e,
                [0, 1],
            )
            for lo, hi, _ in bounds
        ) / (k * Am)
        volume_plus = mp.quad(lambda u: hull(u * S)[1] * (u * S) ** 2 * S, [0, 1]) / (k * Ap)
        uncorrected = sum(bare_masses(H, -H, k / L, mp.sqrt))
        pn = 2 * k * H**2 / L
        assert error < mp.mpf("1e-48")
        assert abs(volume_plus + volume_minus - (bp + bm)) < pn * mp.mpf("1e-34")
        assert abs(uncorrected / pn - 1) < mp.mpf("1e-12")
        # For a spherical positive energy source the proper energy exceeds H c^2.
        hull_proper = mp.quad(lambda r: hull(r)[0] * hull(r)[1] * r * r, [0, S]) / k
        return dict(
            PN_shift_kg=pn,
            exact_uncorrected_shift_kg=uncorrected,
            isolated_core_offset_from_minus_H_kg=offset + H,
            volume_ADM_kg=volume_plus + volume_minus,
            max_relative_PDE_residual=error,
            hull_internal_mass_kg=hull_proper - H,
        )


def undressed_binary(H, L, nr, nang, offset=0.0, exterior=1e-12):
    """Free-space two-center Legendre/Newton solve for the fixed isolated densities.

    nr midpoint cells on each of the three matter panels, nang Gauss latitudes.
    On support i the unknown is (psi-P_i)/(kH/L). Apply the exact vacuum Green
    function to the change in source, keeping the isolated monopoles analytic.
    """
    import mpmath as mp
    import numpy as np
    from numpy.polynomial.legendre import leggauss, legvander
    from scipy.sparse.linalg import LinearOperator, gmres

    k, e, S = 6.67430e-11 / (2 * 299792458.0**2), exterior, 1.0
    if H <= 0 or offset >= H or not 0 < e < 50 or nr < 1 or nang < 2:
        raise ValueError("require signed bodies, 0 < e < I, radial cells and at least two latitudes")
    with mp.workdps(65):
        k_mp = mp.mpf("6.67430e-11") / (2 * mp.mpf("299792458") ** 2)
        e_mp = mp.mpf(repr(exterior))
        H_mp = mp.mpf(repr(H))
        off_mp = mp.mpf(repr(offset))
        m_core_mp = off_mp - H_mp
        m_core = float(m_core_mp)
        p = make_pocket(
            "optimal",
            -4 * k_mp * m_core_mp / e_mp,
            mp.mpf(1) / 2,
            mp.mpf(50) / e_mp,
            mp.mpf(1) / 1024,
            mp.mpf,
            mp.sqrt,
            mp.log,
        )
        outer_end = float(e_mp * p.layers[-1].geometry(mp.mpf(1))[0])
        u_nodes = [(mp.mpf(j) + mp.mpf("0.5")) / nr for j in range(nr)]
        panels = []
        for layer in p.layers:
            rs, Ps, drhos = [], [], []
            for u_mp in u_nodes:
                x_mp, B_mp, _, _, dens_mp, *_ = layer.geometry(u_mp)
                rs.append(float(e_mp * x_mp))
                Ps.append(float(mp.sqrt(B_mp)))
                drhos.append(float(e_mp * layer.width * dens_mp / (4 * nr)))
            panels.append((np.array(rs, dtype=float), np.array(Ps, dtype=float), np.array(drhos, dtype=float)))
        probe_u = [mp.mpf(j) / 16 for j in range(17)]
        core_probe_obs = np.array(
            [float(e_mp * layer.geometry(u_mp)[0]) for layer in p.layers for u_mp in probe_u],
            dtype=float,
        )
    if L <= S + outer_end:
        raise ValueError("the two isotropic matter supports must be disjoint")
    scale = k * H / L
    s = (np.arange(nr) + 0.5) / nr
    # Each panel stores r, isolated P, and r^2 dr (-Laplacian P)/P.
    P_hull = 1 + k * H * (15 - 10 * s**2 + 3 * s**4) / (8 * S)
    hull = (S * s, P_hull, 7.5 * k * H * (1 - s * s) * s * s / (nr * P_hull))
    core = tuple(np.concatenate(parts) for parts in zip(*panels))
    bodies = (hull, core)
    mu, weights = leggauss(nang)
    modes = np.arange(nang)
    V = legvander(mu, nang - 1)
    # The factor (2l+1) of the Legendre projection cancels the radial
    # Green function's 1/(2l+1). Axisymmetry supplies the azimuthal integral.
    project = (weights[:, None] / 2) * V

    def radial_kernel(obs, src):
        small = np.minimum(obs[:, None], src)
        large = np.maximum(obs[:, None], src)
        return (small / large)[..., None] ** modes / large[..., None]

    def translated(r, angles, dz, ref_radius):
        axial = dz + r[:, None] * angles
        distance = np.hypot(axial, r[:, None] * np.sqrt(1 - angles**2))
        continuation = legvander(axial / distance, nang - 1)
        continuation *= (ref_radius / distance[..., None]) ** modes / distance[..., None]
        return distance, continuation

    kernels, translations, rhs, moments = [], [], [], []
    for i, (r, _, drho) in enumerate(bodies):
        other_r = bodies[1 - i][0]
        dz = (1 - 2 * i) * L
        d, transfer = translated(r, mu, dz, other_r[-1])
        translations.append(transfer)
        rhs.append((m_core / H if i == 0 else 1) * L / d)
        kernels.append(radial_kernel(r, r) * drho[None, :, None])
        moments.append(drho[:, None] * (r[:, None] / r[-1]) ** modes)
    rhs = np.concatenate(rhs)

    def project_source(f):
        return [part @ project for part in np.split(f, [nr])]

    def coefficients(projected):
        return [np.sum(w * f, axis=0) for w, f in zip(moments, projected)]

    def green(f):
        projected = project_source(f)
        coeff = coefficients(projected)
        fields = []
        for i in range(2):
            local = np.einsum("rsl,sl->rl", kernels[i], projected[i]) @ V.T
            fields.append(local + translations[i] @ coeff[1 - i])
        return np.concatenate(fields)

    P = np.concatenate((P_hull, core[1]))[:, None]

    def response(field):
        # P/scale * ((1+scale*field/P)^5-1), retaining the sub-ulp tide.
        x = scale * field / P
        return field * (5 + x * (10 + x * (10 + x * (5 + x))))

    field = rhs.copy()
    for _ in range(12):
        residual = field - rhs - green(response(field))
        if np.max(np.abs(residual)) < 2e-12:
            break
        derivative = 5 * (1 + scale * field / P) ** 4

        def jac(vector):
            return vector - green(derivative * vector.reshape(rhs.shape)).ravel()

        step, info = gmres(
            LinearOperator((field.size, field.size), matvec=jac, dtype=float),
            -residual.ravel(),
            atol=0,
            rtol=2e-13,
        )
        if info:
            raise ArithmeticError("undressed Newton linear solve failed")
        field += step.reshape(rhs.shape)
    else:
        raise ArithmeticError("undressed nonlinear residual failed to converge")
    assert np.all(P + scale * field > 0)
    projected = project_source(response(field))
    coeff = coefficients(projected)
    defect = scale / k * (coeff[0][0] + coeff[1][0])
    # Exact nonlinear angular feedback on the hull monopole at this field.
    # Subtract its angular mean symbolically before the fifth power.
    hull_field = field[:nr]
    mean = (hull_field @ (weights / 2))[:, None]
    fluctuation = hull_field - mean
    y = (scale / P_hull[:, None]) * fluctuation
    base = 1 + scale * mean / P_hull[:, None]
    mixed = fluctuation * y * (10 * base**3 + y * (10 * base**2 + y * (5 * base + y)))
    feedback = scale / k * (hull[2] @ mixed @ (weights / 2))

    # Reconstruct on the same meridional mesh for every resolution, including
    # each surface, shell face and symmetry axis. These are not Newton nodes.
    sample = np.linspace(0.0, 1.0, 17)
    angles = 2 * sample - 1
    probes = []
    for i, (r, _, drho) in enumerate(bodies):
        obs = S * sample if i == 0 else core_probe_obs
        d, transfer = translated(obs, angles, (1 - 2 * i) * L, bodies[1 - i][0][-1])
        local = np.einsum("rsl,s,sl->rl", radial_kernel(obs, r), drho, projected[i])
        probes.append(
            local @ legvander(angles, nang - 1).T
            + transfer @ coeff[1 - i]
            + (m_core / H if i == 0 else 1) * L / d
        )
    panels_sampled = np.concatenate(probes).reshape(3, len(sample), len(angles))
    return dict(
        ADM_kg=offset + defect,
        interaction_kg=defect,
        hull_induced_dipole_kg_m=coeff[0][1] * hull[0][-1] * scale / k,
        hull_nonlinear_angular_feedback_kg=feedback,
        scaled_psi_probes=panels_sampled,
        max_scaled_residual=np.max(np.abs(residual)),
    )


def undressed_convergence(H, L, exterior=1e-12):
    """Neutralize the full volume monopole on each grid and check refinement."""
    import mpmath as mp
    import numpy as np
    from scipy.optimize import brentq

    resolutions = ((16, 6), (32, 10), (64, 16))
    grids = []
    for nr, nang in resolutions:

        def solve(offset):
            return undressed_binary(H, L, nr, nang, offset, exterior)

        untuned = solve(0)
        defect = untuned["ADM_kg"]
        root = brentq(
            lambda offset: solve(offset)["ADM_kg"],
            *sorted((0, -2 * defect)),
            xtol=abs(defect) * 2e-13,
            rtol=2e-14,
        )
        tuned = solve(root)
        assert abs(tuned["ADM_kg"]) < 3e-12 * abs(defect)
        grids.append((untuned, root, tuned))
    for i in (1, 2):
        prev, curr = grids[i - 1][0], grids[i][0]
        curr["probe_refinement"] = np.max(abs(curr["scaled_psi_probes"] - prev["scaled_psi_probes"]))
    assert grids[2][0]["probe_refinement"] < 0.4 * grids[1][0]["probe_refinement"]
    for values in ([g[0]["ADM_kg"] for g in grids], [g[1] for g in grids]):
        assert 0 < abs(values[2] - values[1]) < 0.4 * abs(values[1] - values[0])
    with mp.workdps(65):
        kL = mp.mpf("6.67430e-11") / (2 * 299792458**2 * L)
        mass = mp.mpf(H)
        dressed = sum(bare_masses(mass, -mass, kL, mp.sqrt))
        dressed_offset = neutral_offset(mass, kL, mp.sqrt) + mass
    result = dict(
        dressed_ADM_kg=float(dressed), dressed_neutral_offset_from_minus_H_kg=float(dressed_offset)
    )
    for (nr, na), (g, root, tuned) in zip(resolutions, grids):
        row = dict(
            ADM_kg=g["ADM_kg"],
            neutral_offset_from_minus_H_kg=root,
            tuned_ADM_kg=tuned["ADM_kg"],
            core_outer_mid_equatorial_scaled_delta_psi=g["scaled_psi_probes"][2, 8, 8],
            scaled_delta_psi_probe_refinement=g.get("probe_refinement"),
            hull_induced_dipole_kg_m=g["hull_induced_dipole_kg_m"],
            hull_nonlinear_angular_feedback_kg=g["hull_nonlinear_angular_feedback_kg"],
            max_scaled_residual=g["max_scaled_residual"],
        )
        result[f"grid_{nr}x{na}"] = {key: float(value) for key, value in row.items() if value is not None}
    return result


def impulse_worldline(mplus, magnitude, force, time):
    """Finite constant laboratory force on the hull and its opposite on the signed core."""
    c = 299792458.0
    if mplus <= 0 or magnitude <= 0:
        raise ValueError("both mass magnitudes must be positive")
    p = force * time

    def motion(m):
        gamma = sqrt(1 + (p / (m * c)) ** 2)
        return p / (m * gamma), (p / m) * time / (1 + gamma)

    return motion(mplus), motion(magnitude)


def schedule(ramp, cruise, g, c):
    hold = c * atanh(0.84) / g - ramp
    if ramp <= 0 or hold < 0 or cruise < 0:
        raise ValueError("inadmissible throttle schedule")
    return (
        (ramp, 0, g),
        (hold, g, g),
        (ramp, g, 0),
        (cruise, 0, 0),
        (ramp, 0, -g),
        (hold, -g, -g),
        (ramp, -g, 0),
    )


class RetardedRod:
    """The conserved finite rod, evaluated on past light cones of null infinity."""

    c, G, g = 299792458.0, 6.67430e-11, 9.80665

    def __init__(self, mass, L, ramp, cruise, source_order=6):
        import numpy as np
        from numpy.polynomial.legendre import leggauss

        self.mass, self.L = mass, L
        if not 0 < L * self.g / (2 * self.c**2) < 1:
            raise ValueError("rigid worldtube crosses its acceleration horizon")
        self.legs = schedule(ramp, cruise, self.g, self.c)
        spans, self.starts, self.ends = np.array(self.legs).T
        self.edges = np.r_[0.0, np.cumsum(spans)]
        self.etas = np.r_[0.0, np.cumsum(spans * (self.starts + self.ends) / (2 * self.c))]
        x, self.wx = leggauss(source_order)
        self.X = x * L / 2

    def motion(self, t):
        import numpy as np

        i = np.clip(np.searchsorted(self.edges, t, side="right") - 1, 0, len(self.legs) - 1)
        span = self.edges[i + 1] - self.edges[i]
        s = np.clip(t - self.edges[i], 0, span)
        angle = pi * s / span
        mean, diff = (self.starts[i] + self.ends[i]) / 2, (self.starts[i] - self.ends[i]) / 2
        eta = self.etas[i] + (mean * s + diff * span * np.sin(angle) / pi) / self.c
        active = (t >= 0) & (t < self.edges[-1])
        return (
            np.where(active, np.cosh(eta), 1.0),
            np.where(active, np.sinh(eta), 0.0),
            np.where(active, mean + diff * np.cos(angle), 0.0),
            np.where(active, -diff * pi * np.sin(angle) / span, 0.0),
        )

    def intensity(self, tau, mu):
        """dE/(dU du), midpoint dU/dtau and the largest delay residual in s."""
        import numpy as np

        tau, mu = np.asarray(tau)[..., None], np.asarray(mu)[..., None]
        ch, sh, _, _ = self.motion(tau)
        D = ch - mu * sh
        dtau = -self.X * (sh - mu * ch) / (self.c * D)
        for _ in range(3):
            cm, sm, _, _ = self.motion(tau + dtau / 2)
            cx, sx, acc, jerk = self.motion(tau + dtau)
            DX, JX = cx - mu * sx, sx - mu * cx
            N = 1 + self.X * acc / self.c**2
            residual = dtau * (D + 4 * (cm - mu * sm) + DX) / 6 + self.X * JX / self.c
            dtau -= residual / (N * DX)
        deriv = jerk / (N**3 * DX**4) - 3 * acc**2 * JX / (self.c * N**2 * DX**5)
        amp = self.mass * self.L / 2 * (deriv @ self.wx)
        intensity = self.G / (2 * self.c**5) * (1 - mu[..., 0] ** 2) ** 2 * amp**2
        return intensity, D[..., 0], np.max(np.abs(residual))

    def flux_at_U(self, U, order=32):
        """Lab energy and axial momentum flux on a single constant-U cut (seconds)."""
        import numpy as np
        from numpy.polynomial.legendre import leggauss

        nodes, weights = leggauss(order)

        # t,z/c of reference events. Origin is the midpoint at initial turn-on.
        def displacements(lo, span):
            half = np.asarray(span) / 2
            ch, sh, _, _ = self.motion(np.asarray(lo)[..., None] + half[..., None] * (1 + nodes))
            return half * (ch @ weights), half * (sh @ weights)

        dt, dz = displacements(self.edges[:-1], np.diff(self.edges))
        t, z = np.r_[0.0, np.cumsum(dt)], np.r_[0.0, np.cumsum(dz)]
        # Split where either rod endpoint on a leg boundary intersects the cut.
        ch, sh, _, _ = self.motion(self.edges)
        breaks = [-1.0, 1.0]
        for offset in (-self.L / (2 * self.c), 0.0, self.L / (2 * self.c)):
            zp = z + offset * ch
            nonzero = zp != 0
            crossings = (t + offset * sh - U)[nonzero] / zp[nonzero]
            breaks.extend(crossings[(crossings > -1) & (crossings < 1)])
        breaks = np.unique(breaks)
        widths = np.diff(breaks) / 2
        mu = (breaks[:-1, None] + widths[:, None] * (1 + nodes)).ravel()
        wu = (widths[:, None] * weights).ravel()
        cuts = t - mu[:, None] * z
        i = np.clip(np.sum(U >= cuts, axis=1) - 1, 0, len(self.legs) - 1)
        left, right = self.edges[i], self.edges[i + 1]
        delta = U - (t[i] - mu * z[i])
        # The reference worldline is inertial before and after the schedule.
        tau = left + delta
        inside = (U >= cuts[:, 0]) & (U <= cuts[:, -1])
        tau[~inside] = np.where(U < cuts[~inside, 0], U, self.edges[-1] + U - cuts[~inside, -1])
        for _ in range(8):
            ds = np.clip(tau[inside], left[inside], right[inside]) - left[inside]
            dt, dz = displacements(left[inside], ds)
            ch, sh, _, _ = self.motion(left[inside] + ds)
            tau[inside] = (
                left[inside] + ds - (dt - mu[inside] * dz - delta[inside]) / (ch - mu[inside] * sh)
            )
        intensity, _, _ = self.intensity(tau, mu)
        return wu @ intensity, (wu * mu) @ intensity / self.c


def rod_radiation(mass, L=100.0, ramp=86400.0, cruise=86400.0, order=32, source_order=6):
    """Integrate the retarded GW four-momentum on cones through the finite trip."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss

    rod = RetardedRod(mass, L, ramp, cruise, source_order)
    edges, c, G = rod.edges, rod.c, rod.G
    nodes, weights = leggauss(order)
    mu = nodes[None, :]
    light = L / c
    half_coast = (edges[3] + edges[4]) / 2
    breaks = np.unique(np.r_[edges - light, edges, edges + light, half_coast])
    energy = boost_energy = boost_octupole = max_delay = 0.0
    momentum = np.zeros(7)
    comoving = np.zeros(7)
    for lo, hi in zip(breaks, breaks[1:]):
        tau = (lo + hi) / 2 + nodes * (hi - lo) / 2
        ch, sh, acc, _ = rod.motion(tau)
        intensity, D, delay = rod.intensity(tau[:, None], mu)
        max_delay = max(max_delay, delay)
        wt = weights * (hi - lo) / 2
        power = (D * intensity) @ weights
        force = (D * intensity) @ (nodes * weights) / c
        emitted = wt @ power
        energy += emitted
        leg = np.clip(np.searchsorted(edges, (lo + hi) / 2) - 1, 0, 6)
        momentum[leg] += wt @ force
        comoving[leg] += wt @ (ch * force - sh * power / c)
        if hi <= half_coast:
            boost_energy += emitted
            boost_octupole += wt @ (ch * (24 / 35) * G * (mass * L) ** 2 * acc**4 / c**7)
    # Compact rest-frame interference integrates to a boundary term on each leg.
    interference = np.array(
        [(16 / 105) * G * (mass * L) ** 2 * (end**3 - start**3) / c**7 for _, start, end in rod.legs]
    )
    net = sum(momentum)
    return dict(
        rod_retarded_energy_J=energy,
        boost_retarded_energy_J=boost_energy,
        boost_compact_octupole_J=boost_octupole,
        rod_energy_fraction=energy / (mass * c**2),
        rod_GW_momentum_kg_m_s=net,
        source_recoil_kg_m_s=-net,
        spinup_GW_momentum_kg_m_s=sum(momentum[:3]),
        coast_GW_momentum_kg_m_s=momentum[3],
        brake_GW_momentum_kg_m_s=sum(momentum[4:]),
        rest_first_ramp_momentum_kg_m_s=comoving[0],
        rest_compact_first_ramp_kg_m_s=interference[0],
        rest_seven_leg_max_error_in_ramp_units=max(abs(comoving - interference)) / interference[0],
        light_cone_residual_s=max_delay,
    )


def flight_example(mass, L=100.0, ramp=86400.0, cruise=86400.0, retarded_time=None):
    """Special-relativistic reference worldline with half-cosine throttle ramps."""
    from scipy.integrate import quad

    c, G, g = 299792458.0, 6.67430e-11, 9.80665
    target = atanh(0.84)
    if L <= 0:
        raise ValueError("separation must be positive")
    t = z = eta = tau = 0.0
    for duration, start, end in schedule(ramp, cruise, g, c):

        def rapidity(s):
            return (
                eta
                + ((start + end) * s / 2 + (start - end) * duration * sin(pi * s / duration) / (2 * pi))
                / c
            )

        if duration:
            t += quad(lambda s: cosh(rapidity(s)), 0, duration)[0]
            z += c * quad(lambda s: sinh(rapidity(s)), 0, duration)[0]
            tau += duration
            eta = rapidity(duration)
        if start == g and end == 0:
            assert abs(eta - target) < 1e-14
    assert abs(eta) < 1e-14
    grav = G * mass / L**2
    mu0 = 4 * pi * 1e-7  # nominal SI value for this engineering estimate
    force = mass * (g - grav)
    # Leading, slow-motion quadrupole diagnostic for the first ramp only.
    radiation = (8 / 15) * G * (mass * L) ** 2 / c**5 * g**2 * pi**2 / (8 * ramp)
    cut = ramp / 2 if retarded_time is None else retarded_time
    power, force_z = RetardedRod(mass, L, ramp, cruise).flux_at_U(cut)
    return dict(
        proper_time_s=tau,
        coordinate_time_s=t,
        range_m=z,
        final_rapidity=eta,
        cruise_gamma=cosh(target),
        delivery_mass_ratio_at_cruise=cosh(target) + abs(sinh(target)),
        delivery_mass_ratio_at_rest=1.0,
        flux_retarded_cut_s=cut,
        GW_power_on_cut_W=power,
        GW_z_momentum_flux_on_cut_N=force_z,
        gravity_m_s2=grav,
        thrust_N=force,
        coast_force_N=-mass * grav,
        brake_force_N=mass * (-g - grav),
        tidal_gradient_s2=2 * grav / L,
        equal_field_T_1m_loops=sqrt(mu0 * mass * (g + grav) * L**4 / (6 * pi)),
        first_ramp_quadrupole_energy_J=radiation,
        first_ramp_fraction_of_hull_rest_energy=radiation / (mass * c * c),
        **rod_radiation(mass, L, ramp, cruise),
    )


def verify():
    """Exercise the interior optimizer, endpoint optimizer, mass normalization and trip."""
    import mpmath as mp

    assert shell_radius(1, 2, 1) == 2 and shell_radius(1, 2, 4) == 4 / 3
    assert abs(infimum(1, 2, 4) - 4) < 1e-14
    assert infimum(1e-8, 1, 1) < 0.001
    with mp.workdps(55):
        kL, H, E = mp.mpf("1e-8"), mp.mpf(100), mp.mpf(5)
        core = neutral_offset(H, kL, mp.sqrt, E)
        bc = 2 * E / (1 + mp.sqrt(1 - 8 * kL * E))
        bp = 2 * H / (1 + kL * bc + mp.sqrt((1 + kL * bc) ** 2 - 4 * kL * H))
        bm = core / (1 + kL * (bp + 2 * bc))
        assert abs(bp + bm + bc) < mp.mpf("1e-45")
    (vp, xp), (vm, xm) = impulse_worldline(11, 10, 2, 1)
    assert vp < vm and xp < xm
    (vp, xp), (vm, xm) = impulse_worldline(10, 10, 2, 1e11)
    assert vp == vm and xp == xm and vp > 0.99 * 299792458
    binary_example(10**9)
    binary_example(10**9, neutral=False)
    trip = flight_example(10**9)
    fine = rod_radiation(10**9, order=48, source_order=10)
    for name in ("rod_retarded_energy_J", "rod_GW_momentum_kg_m_s"):
        assert abs(trip[name]/fine[name] - 1) < 1e-8
    assert 0 < fine["rod_GW_momentum_kg_m_s"] * 299792458 < fine["rod_retarded_energy_J"]
    assert fine["rest_seven_leg_max_error_in_ramp_units"] < 1e-8
    assert abs(trip["delivery_mass_ratio_at_cruise"] - sqrt(11.5)) < 2e-14
    rod = RetardedRod(1e9, 100., 86400., 86400., source_order=10)
    power, force = rod.flux_at_U(trip["flux_retarded_cut_s"], order=48)
    assert abs(force/trip["GW_z_momentum_flux_on_cut_N"] - 1) < 1e-9 and 0 < force*rod.c < power
    assert rod.flux_at_U(-1.) == (0., 0.) and rod.flux_at_U(1.6e8) == (0., 0.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("auto", "arb", "preview"), default="auto")
    parser.add_argument("--mass", type=int, choices=(10**6, 10**9, 10**12))
    parser.add_argument("--profile", choices=("vdb", "optimal"))
    parser.add_argument("--binary", action="store_true", help="dressed and undressed two-body constraints")
    parser.add_argument("--flight", action="store_true", help="signed-inertia reference trip")
    parser.add_argument(
        "--retarded-time",
        type=float,
        metavar="SECONDS",
        help="evaluate the flight flux on this fixed laboratory U cut",
    )
    parser.add_argument("--verify", action="store_true", help="run short consistency checks")
    args = parser.parse_args()
    if args.verify:
        verify()
        print("Variational, two-body constraint, and worldline checks passed.")
    flight = args.flight or args.retarded_time is not None
    binary_only = args.binary or flight or args.verify
    if args.binary:
        k = 6.67430e-11 / (2 * 299792458.0**2)
        print("Finite-compactness comparison (kH/S=0.02, e=0.25 m, L=5 m)")
        for key, value in undressed_convergence(0.02 / k, 5.0, 0.25).items():
            print(f"  {key} = {value}")
    for mass in (args.mass,) if args.mass else (10**6, 10**9, 10**12):
        results = {}
        if args.binary:
            results["isolated masses +H and -H"] = binary_example(mass, neutral=False)
            results["neutral axisymmetric initial data"] = binary_example(mass)
            for L in (100.0, 5.0):
                results[f"undressed fixed profiles, L={L:g} m"] = undressed_convergence(mass, L)
        if flight:
            results["reference trajectory"] = flight_example(mass, retarded_time=args.retarded_time)
        if args.profile or not binary_only:
            backend = args.backend
            if backend == "auto":
                try:
                    import flint  # noqa: F401

                    backend = "arb"
                except ImportError:
                    backend = "preview"
            for kind in (args.profile,) if args.profile else ("vdb", "optimal"):
                results[f"{kind} ({backend})"] = (certify if backend == "arb" else preview)(kind, mass)
        for title, result in results.items():
            print(f"{mass} kg  {title}")
            for name, value in result.items():
                print(f"  {name} = {value.str(14) if hasattr(value,'str') else value}")


if __name__ == "__main__":
    main()
