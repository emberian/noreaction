"""Partial-wave absorption and Hawking emission in units G = c = hbar = M = 1.

spin labels the field. mode is l for bosons and signed Dirac kappa for fermions.
mu is M times the rest mass, coupling is qQ (alpha * z * Z in SI conventions),
and metric_charge is Q/sqrt(4*pi*epsilon_0*G)/M in SI. All frequencies are
measured at infinity. Run with --help for numerical examples.
"""
import argparse
import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from math import exp, expm1, log, pi, sqrt

import numpy as np
from scipy.constants import G, alpha, c, e, epsilon_0, hbar
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import eval_jacobi, expit, roots_legendre


@dataclass(frozen=True)
class Scattering:
    absorption: float
    reflection: float

    @property
    def flux_error(self):
        return abs(self.absorption + self.reflection - 1)


def _far_basis(spin, mode, w, mu, g, q2, r, order):
    """Jost waves without their unit-modulus phases at the matching radius.

    In the eigenbasis of H(0), dY/dr = H(1/r)Y. Insert
    exp(lambda*r) r^nu sum(v_n/r^n). At each order the nonresonant
    component follows by division by the eigenvalue gap. The resonant
    component follows from the solvability condition at the next order.
    """
    k = np.sqrt((w-mu)*(w+mu))
    angular = mode*(mode+1)
    nterms = order + 2
    inv_f = np.zeros(nterms)
    inv_f[0] = 1.
    inv_f[1] = 2.
    for n in range(2, nterms):
        inv_f[n] = 2*inv_f[n-1] - q2*inv_f[n-2]
    inv_sqrt = np.zeros(nterms)
    inv_sqrt[0] = 1.
    # Coefficients of (1 - 2z + q2*z*z)^(-1/2).
    for n in range(1, nterms):
        inv_sqrt[n] = ((2*n-1)*inv_sqrt[n-1] -
                       (n-1)*q2*inv_sqrt[n-2])/n
    H = np.zeros((w.size, nterms, 2, 2), complex)
    basis = np.ones((w.size, 2, 2), complex)
    if spin == 0.5:
        mixing = mu/(w+k)
        basis[:, 0, 1] = basis[:, 1, 0] = mixing
        basis /= np.sqrt(2*k/(w+k))[:, None, None]
        H[:, :, 0, 0] = -1j*w[:, None]*inv_f
        H[:, 1:, 0, 0] += 1j*g[:, None]*inv_f[:-1]
        H[:, :, 1, 1] = -H[:, :, 0, 0]
        H[:, :, 0, 1] = 1j*mu*inv_sqrt
        H[:, 1:, 0, 1] += mode[:, None]*inv_sqrt[:-1]
        H[:, :, 1, 0] = H[:, :, 0, 1].conj()
    else:
        basis[:, 1, 0] = -1j*k
        basis[:, 1, 1] = 1j*k
        H[:, :, 0, 1] = inv_f
        H[:, :, 1, 0] = -w[:, None]**2*inv_f
        H[:, 1:, 1, 0] += (2*w*g)[:, None]*inv_f[:-1]
        H[:, 2:, 1, 0] -= g[:, None]**2*inv_f[:-2]
        H[:, 0, 1, 0] += mu*mu
        H[:, 2, 1, 0] += angular
        H[:, 3, 1, 0] += 2*(1-spin**2)
        if spin == 0:
            H[:, 4, 1, 0] -= 2*q2
    H = np.linalg.inv(basis)[:, None] @ H @ basis[:, None]
    H[:, 1:] *= ((1/r[:, None])**np.arange(nterms-1))[:, :, None, None]
    waves = np.empty_like(basis)
    for j, eigenvalue in enumerate((-1j*k, 1j*k)):
        other = 1-j
        nu = H[:, 1, j, j]
        terms = np.zeros((w.size, order+1, 2), complex)
        terms[:, 0, j] = 1
        for n in range(1, order+1):
            forcing = np.einsum('iab,iab->i', H[:, 1:n+1, other], terms[:, n-1::-1])
            terms[:, n, other] = (forcing + (n-1-nu)*terms[:, n-1, other])/(2*eigenvalue*r)
            forcing = np.einsum('iab,iab->i', H[:, 2:n+2, j], terms[:, n-1::-1])
            terms[:, n, j] = -(H[:, 1, j, other]*terms[:, n, other] + forcing)/n
        waves[:, :, j] = np.einsum('iab,ib->ia', basis, terms.sum(axis=1))
    return waves


def scatter(spin, mode, w, mu=0., coupling=0., metric_charge=0., *,
            order=16, far_scale=1., rtol=2.3e-14):
    """Integrate a unit ingoing horizon wave and measure both scattered fluxes.

    For spin 1 with nonzero mass only the decoupled transverse vector channel
    is returned. Spin 2 is the Schwarzschild axial vacuum perturbation.
    """
    if spin not in (0, 0.5, 1, 2) or int(mode) != mode:
        raise ValueError("Use a supported spin and integral partial-wave label.")
    if (spin == 0.5 and not mode) or (spin != 0.5 and mode < spin):
        raise ValueError("Invalid angular momentum.")
    if not (w > mu >= 0 and abs(metric_charge) < 1 and far_scale > 0 and order >= 4):
        raise ValueError("Require w > mu >= 0, subextremality and a valid far expansion.")
    if spin == 2 and (mu or coupling or metric_charge):
        raise ValueError("The spin-2 equation requires neutral Schwarzschild vacuum.")
    absorption, reflection = _solve_modes(spin, np.array([mode]), np.array([w]), mu,
                                          coupling, metric_charge, order, far_scale, rtol)
    return Scattering(float(absorption[0]), float(reflection[0]))


def _solve_modes(spin, modes, frequencies, mu, g, metric_charge, order, far_scale, rtol):
    """Advance independent modes on a common grid in log horizon offset."""
    w, mode, g = np.broadcast_arrays(frequencies, modes, g)
    q2 = metric_charge**2
    gap = 2*sqrt(1-q2)
    horizon = 1 + gap/2
    k = np.sqrt((w-mu)*(w+mu))
    p = w - g/horizon
    coulomb = (2*w*w-mu*mu-w*g)/k
    r_far = far_scale*np.maximum(20., (36+2*abs(mode)+coulomb**2)/k)
    if np.any(r_far <= 5):
        raise ValueError("Increase the outer matching radius beyond the integration split.")
    x_far = np.log((r_far-horizon)/gap)
    ell2 = mode*(mode+1)
    shape = (2, w.size)
    # Factor exp(-ip r*) on the inner interval. Switch to the physical
    # wave outside so arbitrarily slow particles accumulate the Coulomb
    # phase rather than the much faster artificial horizon carrier phase.
    single = w.size == 1
    freq, label, charge, momentum, horizon_freq, angular = (
        (v.item() if single else v) for v in (w, mode, g, k, p, ell2))
    exponential, root = (exp, sqrt) if single else (np.exp, np.sqrt)
    def advance(state, start, finish, inner):
        if single:
            start, finish = np.asarray(start).item(), np.asarray(finish).item()
        span = finish-start
        def rhs(t, flat):
            offset = gap*exponential(start+t*span)
            r = horizon + offset
            inv = 1/r
            f = offset*(offset+gap)*inv**2
            jac = span*r**2/(offset+gap)
            a, b = flat if single else flat.reshape(shape)
            shift = charge*offset*inv/horizon
            if spin == 0.5:
                mix = root(f)*(label*inv+1j*mu)
                energy = shift if inner else freq-charge*inv
                da = -1j*energy*a + mix*b
                db = mix.conjugate()*a + 1j*(energy + (2*horizon_freq if inner else 0))*b
            else:
                barrier = f*inv**2*(angular+2*(1-spin**2)*inv -
                                      (2*q2*inv**2 if spin == 0 else 0))
                if inner:
                    da = b
                    db = (barrier+f*mu**2-shift*(2*horizon_freq+shift))*a+2j*horizon_freq*b
                else:
                    da = b
                    db = (barrier - momentum**2 + (2*freq*charge-2*mu**2)*inv
                          + (q2*mu**2-charge**2)*inv**2)*a
            if single:
                return jac*da, jac*db
            return np.array([jac*da, jac*db]).ravel()
        result = solve_ivp(rhs, (0, 1), state.ravel(), method='DOP853', rtol=rtol,
                           atol=rtol*0.002, t_eval=[1.])
        if not result.success:
            raise ArithmeticError(result.message)
        return result.y[:, -1].reshape(shape).copy()

    split = log((5.-horizon)/gap)
    initial = np.array([np.ones(w.size, complex), np.zeros(w.size, complex)])
    state = advance(initial, -78., split, True)
    if spin != 0.5:
        state[1] -= 1j*p*state[0]
    state = advance(state, split, x_far, False)
    waves = _far_basis(spin, mode, w, mu, g, q2, r_far, order)
    incoming, outgoing = np.linalg.solve(waves, state.T[:, :, None])[:, :, 0].T
    flux_ratio = 1. if spin == 0.5 else p/k
    return flux_ratio/abs(incoming)**2, abs(outgoing/incoming)**2


def matched_threshold(spin, fraction, **settings):
    """Energy/kT at the first rising crossing of the lowest angular channel."""
    if not 0 < fraction < 1:
        raise ValueError("The target fraction must be strictly between zero and one.")
    mu = float(settings.get("mu", 0.0))
    metric_charge = float(settings.get("metric_charge", 0.0))
    if mu < 0 or abs(metric_charge) >= 1:
        raise ValueError("Require mu >= 0 and a subextremal exterior.")
    mode = 1 if spin == 0.5 else int(spin)
    def residual(w):
        return scatter(spin, mode, w, **settings).absorption - fraction
    step = 0.5
    hi = mu + step
    while residual(hi) < 0:
        step *= 2
        hi = mu + step
    lo = mu + min(.05, .5*(hi - mu))
    while residual(lo) > 0:
        lo = mu + .5*(lo - mu)
        if lo <= mu + max(1e-15, mu*1e-15):
            raise ValueError("Target fraction is already exceeded at the continuum threshold.")
    root = brentq(residual, lo, hi, xtol=min(5e-15, (lo - mu)*1e-13))
    if metric_charge == 0.0:
        return 8*pi*root
    gap = 2*sqrt(1 - metric_charge**2)
    horizon = 1 + gap/2
    temp = gap/(4*pi*horizon**2)
    return root/temp


def angular_sum(spin, w, mu=0., coupling=0., metric_charge=0., *,
                modes=7, **settings):
    """Sum of transmission factors per internal state, including m degeneracy."""
    return float(_summed_spectrum(spin, np.array([w]), mu, coupling, metric_charge,
                                  modes, **settings)[0])


def _summed_spectrum(spin, w, mu, g, metric_charge, modes,
                     rtol=3e-9, order=16, far_scale=1.):
    if (modes < 1 or order < 4 or far_scale <= 0 or rtol <= 0 or spin not in (0, .5, 1, 2)
            or np.any(w <= mu) or mu < 0):
        raise ValueError("Invalid mode sum or continuum frequency.")
    if abs(metric_charge) >= 1 or (spin == 2 and (mu or g or metric_charge)):
        raise ValueError("Invalid background for this field.")
    if spin == .5:
        labels = np.arange(1, modes+1)
        weights = 2*labels
        if mu:
            labels = np.r_[labels, -labels]
            weights = np.r_[weights, weights]*.5
    else:
        labels = np.arange(int(spin), int(spin)+modes)
        weights = 2*labels+1
    label_grid = np.repeat(labels, w.size)
    frequencies = np.tile(w, labels.size)
    transmission, _ = _solve_modes(spin, label_grid, frequencies, mu, np.tile(g, labels.size) if np.ndim(g) else g, metric_charge,
                                    order, far_scale, rtol)
    total = weights @ transmission.reshape(labels.size, w.size)
    if spin == 1 and mu:
        # One axial polarization above, two polar polarizations for l>=1,
        # one polar monopole. Report per physical polarization.
        polar, _ = _vector_polar_grid(label_grid, frequencies, mu, g, metric_charge,
                                      order, far_scale, rtol)
        monopole, _ = _vector_polar_grid(np.zeros(w.size), w, mu, g, metric_charge,
                                         order, far_scale, rtol)
        total = (total + weights @ polar.reshape(labels.size, w.size) + monopole)/3
    return total


def emission_moments(spin, mu=0., coupling=0., metric_charge=0., *,
                     nodes=64, modes=7, tail=34., rtol=3e-9):
    """Number, power and momentum-squared rates per state in natural units.

    Fixed Gauss-Legendre rule on the continuum with a thermal tail cutoff
    above the larger of the mass and horizon chemical potential.
    """
    if mu < 0 or abs(metric_charge) >= 1 or nodes < 2 or modes < 1 or tail <= 0 or rtol <= 0:
        raise ValueError("Require a subextremal exterior and positive integration scales.")
    gap = 2*sqrt(1-metric_charge**2)
    horizon = 1+gap/2
    temp = gap/(4*pi*horizon**2)
    chem = coupling/horizon
    edge = max(mu, chem) + tail*temp
    roots, weights = roots_legendre(nodes)
    w = mu + (roots+1)*(edge-mu)/2
    x = (w-chem)/temp
    transmission = _summed_spectrum(spin, w, mu, coupling, metric_charge, modes, rtol)
    if spin == .5:
        occupancy = transmission*expit(-x)
    else:
        regular = (abs(x) > 1e-8) | (chem <= mu)
        occupancy = np.empty_like(x)
        # This form also handles a negative Bose exponent in the
        # superradiant band without exponentially large intermediates.
        x_reg = x[regular]
        sgn = np.where(x_reg < 0, -1.0, 1.0)
        occupancy[regular] = (transmission[regular]*np.exp(-np.maximum(x_reg, 0)) /
                              (-np.expm1(-np.maximum(abs(x_reg), 1e-300))*sgn))
        if np.any(~regular):
            dw = min(temp*1e-6, .5*(chem-mu))
            pair = _summed_spectrum(spin, np.array([chem-dw, chem+dw]), mu,
                                    coupling, metric_charge, modes, rtol)
            occupancy[~regular] = temp*(pair[1]-pair[0])/(2*dw)
    return np.array([np.ones_like(w), w, (w-mu)*(w+mu)]) @ (weights*occupancy)*(edge-mu)/(4*pi)


def vector_polar(ell, w, mu, coupling=0., metric_charge=0., *,
                 order=14, far_scale=1., rtol=2e-10):
    """Even-parity massive charged W field (gyromagnetic ratio two).

    Returns sums over the one (l=0) or two (l>=1) polar channels.
    Radial amplitudes are t=r W_t, X=r(D_r W_t-D_t W_r), h and
    H=f(h'-W_r), where W_A=h d_A Y. Flux is Im(t* X-L h* H).
    Here a star denotes complex conjugation. The algebraic W_r constraint
    has denominator mu^2, so the exactly massless field is solved separately.
    """
    if (ell != int(ell) or ell < 0 or not w > mu > 0 or abs(metric_charge) >= 1
            or order < 4 or far_scale <= 0 or rtol <= 0):
        raise ValueError("Invalid massive vector mode.")
    absorption, reflection = _vector_polar_grid(np.array([ell]), np.array([w]),
                                                mu, coupling, metric_charge, order,
                                                far_scale, rtol)
    return float(absorption[0]), float(reflection[0])


def _vector_polar_grid(ell, w, mu, g, metric_charge, order, far_scale, rtol):
    """Batched polar system with a propagated Lorenz constraint."""
    ell, w, g = np.broadcast_arrays(ell, w, g)
    has_angular = bool(ell[0])
    if np.any((ell > 0) != has_angular):
        raise ValueError("Batch the monopole separately.")
    L = ell*(ell+1)
    horizon = 1+sqrt(1-metric_charge**2)
    gap = 2*(horizon-1)
    p = w-g/horizon
    k = np.sqrt((w-mu)*(w+mu))
    eta = (2*w*w-mu*mu-w*g)/k
    far = far_scale*np.maximum(30., (40+2*ell+eta**2)/k)
    channels = 2 if has_angular else 1
    dim = 2*channels+1
    count = w.size

    def action(z, f, v):
        # State has shape [frequency, field, solution]. u=r f W_r is
        # propagated by D.W=0, avoiding division by mu^2 or (w-g/r).
        t, X, u = v[:, 0], v[:, 1], v[:, -1]
        h, H = (v[:, 2], v[:, 3]) if has_angular else (0., 0.)
        energy = (w[:, None]-g[:, None]*z)
        dt = f*z*t + f*X - 1j*energy*u
        dX = (L[:, None]*z*z+mu**2)*t + 1j*energy*L[:, None]*z*h
        dX -= 1j*g[:, None]*z*z*u+f*z*X
        du = -1j*energy*t + f*z*(L[:, None]*h-u)
        if has_angular:
            return np.stack([dt, dX, H+z*u, 1j*energy*z*t+(f*mu**2-energy**2)*h, du], axis=1)
        return np.stack([dt, dX, du], axis=1)

    # Ingoing states each carry current p. If v=W_t/p and h multiplies
    # d_A Y, the horizon current is p*(mu^2*r+^2*|v|^2+L*|h-i v|^2).
    initial = np.zeros((count, dim, channels), complex)
    initial[:, 0, 0] = initial[:, -1, 0] = p/mu
    initial[:, 1, 0] = 1j*mu+g/(mu*horizon**2)
    if has_angular:
        initial[:, 2, 0] = 1j/(mu*horizon)
        initial[:, 1, 1] = -np.sqrt(L)/horizon
        initial[:, 2, 1] = 1/np.sqrt(L)
        initial[:, 3, 1] = -1j*p/np.sqrt(L)

    def advance(state, start, end, carrier):
        span = end-start
        def rhs(t, flat):
            offset = gap*np.exp(start+t*span)
            r = horizon+offset
            f = offset*(gap+offset)/r**2
            v = flat.reshape(initial.shape)
            dv = action(np.asarray(1/r).reshape(-1, 1), np.asarray(f).reshape(-1, 1), v)
            if carrier:
                dv += 1j*p[:, None, None]*v
            return (dv*np.asarray(span*r**2/(gap+offset)).reshape(-1, 1, 1)).ravel()
        res = solve_ivp(rhs, (0, 1), state.ravel(), method="DOP853", rtol=rtol,
                        atol=rtol*0.002, t_eval=[1.])
        if not res.success:
            raise ArithmeticError(res.message)
        return res.y[:, -1].reshape(initial.shape)
    split = log((5.-horizon)/gap)
    state = advance(initial, -38., split, True)
    state = advance(state, split, np.log((far-horizon)/gap), False)

    # Four physical Jost columns for l>=1 (two for l=0) and one zero
    # eigenvalue constraint mode. Only the physical columns carry flux.
    basis = np.zeros((count, dim, dim), complex)
    for offset, sign in ((0, -1), (channels, 1)):
        basis[:, 0, offset] = sign*1j*k/mu
        basis[:, 1, offset] = mu
        basis[:, -1, offset] = -1j*w/mu
        if has_angular:
            basis[:, 2, offset+1] = 1/np.sqrt(L)
            basis[:, 3, offset+1] = sign*1j*k/np.sqrt(L)
    basis[:, 1, -1] = 1j*w
    basis[:, -1, -1] = 1
    inv_basis = np.linalg.inv(basis)
    # Taylor coefficients of the analytic rational ODE at z=1/r=0,
    # extracted on a circle inside both RN poles by Cauchy's formula.
    radius = .25/horizon
    angles = 2*pi*np.arange(4*(order+2))/(4*(order+2))
    matrices = []
    for z in radius*np.exp(1j*angles):
        f = 1-2*z+metric_charge**2*z*z
        matrices.append(inv_basis @ action(z, f, basis)/f)
    H = (np.fft.fft(matrices, axis=0)[:order+2]/len(angles)).swapaxes(0, 1)
    H[:, 1:] *= ((radius*far[:, None])**(-np.arange(order+1, dtype=float))/radius)[:, :, None, None]
    waves = basis.copy()
    for j in range(dim-1):
        sign = -1 if j < channels else 1
        same = np.arange(channels)+(0 if sign < 0 else channels)
        other = (same+channels)%(2*channels)
        nu = sign*1j*eta
        terms = np.zeros((count, order+1, dim), complex)
        terms[:, 0, j] = 1
        for n in range(1, order+1):
            force = np.einsum('bnij,bnj->bi', H[:, 1:n+1], terms[:, n-1::-1])
            force += (n-1-nu)[:, None]*terms[:, n-1]
            terms[:, n, other] = force[:, other]/(sign*2j*k*far)[:, None]
            terms[:, n, -1] = force[:, -1]/(sign*1j*k*far)
            force = np.einsum('bnij,bnj->bi', H[:, 2:n+2], terms[:, n-1::-1])
            force += np.einsum('bij,bj->bi', H[:, 1], terms[:, n])
            terms[:, n, same] = -force[:, same]/n
        waves[:, :, j] = np.einsum('bij,bj->bi', basis, terms.sum(axis=1))
    amplitudes = np.linalg.solve(waves, state)
    inv_in = np.linalg.inv(amplitudes[:, :channels])
    reflected = amplitudes[:, channels:-1] @ inv_in
    return (p/k*np.sum(abs(inv_in)**2, axis=(1, 2)),
            np.sum(abs(reflected)**2, axis=(1, 2)))


def cap_absorption(spin, w, half_angle, pupil, modes=12):
    """Neutral axially symmetric helicity pupil with total J_z = spin.

    pupil(u) gives the *angular amplitude* at u=cos(theta), including any
    apodization and phase. Returns lower and upper bounds from the retained
    multipoles. Missing incident norm bounds their entire contribution.
    """
    from scipy.integrate import quad_vec
    if w <= 0 or not 0 < half_angle <= pi or spin not in (0, .5, 1, 2) or modes < 1:
        raise ValueError("Invalid aperture or mode set.")
    orders = np.arange(modes)
    j = spin+orders
    # Integrate in t=(1-cos(theta))/2 for conditioning at small apertures.
    edge = np.sin(half_angle/2)**2
    def integrand(t):
        u = 1-2*t
        amplitude = pupil(u)
        rotated = (1-t)**spin*eval_jacobi(orders, 0, 2*spin, u)
        return np.r_[amplitude*rotated, abs(amplitude)**2]
    integrals, _ = quad_vec(integrand, 0, edge, epsabs=1e-100, epsrel=1e-11)
    norm = integrals[-1].real
    if norm <= 0:
        raise ValueError("Pupil has zero incident power.")
    fractions = (2*j+1)*abs(integrals[:-1])**2/norm
    labels = orders + (1 if spin == .5 else int(spin))
    transmissions, _ = _solve_modes(spin, labels, np.full(modes, w), 0., 0., 0.,
                                     16, 1., 3e-10)
    captured = float(fractions @ transmissions)
    # The trace bound below applies to all incident states on this cap. The
    # residual norm here bounds the neglected modes for this specific pupil.
    return captured, float(min(1., captured + max(0., 1-fractions.sum())))


def capture_ceiling(mode_sum, half_angle, k_sigma=0.):
    """Aperture and Gaussian centering bounds for neutral absorption.

    mode_sum is the complete per-helicity sum of (2j+1) Gamma_j. k_sigma
    uses physical wavenumber times one Cartesian standard deviation. A
    truncated mode sum alone does not bound its omitted transmission tail.
    """
    if mode_sum < 0 or k_sigma < 0 or not 0 < half_angle <= pi:
        raise ValueError("Invalid absorption, aperture or uncertainty.")
    b = k_sigma**2
    coherence = -expm1(-2*b)/(2*b) if b else 1.
    return min(1., mode_sum*np.sin(half_angle/2)**2, mode_sum*coherence)


def independent_massless(spin, mode, w, degree=70):
    """Independent Schwarzschild check using Arb Taylor arithmetic and mpmath.

    Finite Taylor and asymptotic truncations are checked by refinement. Ball
    arithmetic for the coefficients alone does not enclose the omitted terms.
    """
    from flint import acb, acb_poly, arb, ctx
    import mpmath as mp
    if spin not in (0, .5, 1, 2) or w <= 0 or degree < 30:
        raise ValueError("Invalid Schwarzschild comparison.")
    if int(mode) != mode or (spin == .5 and not mode) or (spin != .5 and mode < spin):
        raise ValueError("Invalid angular momentum.")
    with mp.workdps(55), ctx.workprec(176):
        w_mp = mp.mpf(str(w))
        iw = mp.j*w_mp
        far = 64/w_mp + 10
        # Outgoing e^(iw r*) sum c_n/r^n. Spinors use the + SUSY partner,
        # independent of the two-component Dirac implementation in scatter.
        z = mp.mpf(1)/far
        barrier = [mp.mpf(0) for _ in range(degree+2)]
        if spin == .5:
            inv_root = mp.mpf(1)
            for n in range(degree):
                root = -inv_root/(2*n-1)
                barrier[n+2] -= mode*root
                if n+3 < len(barrier):
                    barrier[n+3] += mode*inv_root
                inv_root *= mp.mpf(2*n+1)/(n+1)
            barrier[2] += mode**2
        else:
            barrier[2:4] = [mode*(mode+1), 2*(1-spin**2)]
        coeff = [mp.mpc(1)]
        for n in range(1, degree+1):
            value = n*(n-1)*coeff[-1]
            if n >= 2:
                value -= 2*n*(n-2)*coeff[-2]
            value -= sum(barrier[j]*coeff[n+1-j] for j in range(2, n+2))
            coeff.append(value/(2*iw*n))
        out = mp.polyval(coeff[::-1], z)
        dout = iw*out - (1-2*z)*z*mp.polyval([n*coeff[n] for n in range(degree, -1, -1)], z)

        # y=sqrt(f), D da/dy=4b, D db/dy=4V a + 8iw b for the
        # horizon-regular field a=e^(iw r*)phi, b=da/dr*.
        y = acb_poly([0, 1])
        D = y*(1-y*y)**2
        if spin == .5:
            V4 = mode**2*y**2*(1-y*y)**2 + (acb(mode)/2)*D*(1-3*y*y)
        else:
            V4 = y*y*(1-y*y)**2*(mode*(mode+1)+(1-spin**2)*(1-y*y))
        frequency = acb(0, arb(str(w)))
        center, end = arb(0), (1-arb(2)/arb(str(far))).sqrt()
        a, b = acb(1), acb(0)
        while center < end:
            # Bound the step by distances to the regular singular points
            # and by the local phase change near the irregular point y=1.
            step = min(end-center, (1-center)/4)
            if center > 0:
                step = min(step, center/3, (1-center)**2/(2*arb(str(w))))
            arg = acb_poly([center, step])
            den = D(arg).coeffs()
            pot = (V4(arg)*step).coeffs()
            aa, bb = [a], [b]
            for n in range(1, degree+1):
                if center == 0:
                    # Frobenius recurrence for the regular ingoing branch.
                    a_rhs = -sum(den[j]*(n+1-j)*aa[n+1-j] for j in range(2, min(n+1, len(den))))
                    b_rhs = -sum(den[j]*(n+1-j)*bb[n+1-j] for j in range(2, min(n+1, len(den))))
                    b_rhs += sum(pot[j]*aa[n-j] for j in range(1, min(n+1, len(pot))))
                    bnew = b_rhs/(n*den[1]-8*frequency*step)
                    anew = (a_rhs+4*step*bnew)/(n*den[1])
                else:
                    a_rhs = 4*step*bb[-1]
                    b_rhs = 8*frequency*step*bb[-1]
                    b_rhs += sum(pot[j]*aa[n-1-j] for j in range(min(n, len(pot))))
                    for j in range(1, min(n, len(den))):
                        a_rhs -= den[j]*(n-j)*aa[n-j]
                        b_rhs -= den[j]*(n-j)*bb[n-j]
                    anew, bnew = a_rhs/(n*den[0]), b_rhs/(n*den[0])
                aa.append(anew)
                bb.append(bnew)
            a, b = sum(aa).mid(), sum(bb).mid()
            if step == end-center or (end-center-step).contains(0):
                break
            center = (center+step).mid()
        def to_mp(value):
            return mp.mpc(value.real.mid().str(48, radius=False), value.imag.mid().str(48, radius=False))
        val = to_mp(a)
        deriv = to_mp(b) - iw*val
        det = out.conjugate()*dout - out*dout.conjugate()
        incoming = (val*dout-deriv*out)/det
        outgoing = (out.conjugate()*deriv-dout.conjugate()*val)/det
        return Scattering(float(1/abs(incoming)**2), float(abs(outgoing/incoming)**2))


# Hot free-field electroweak counting, charge magnitude and states per sign.
# The two charged scalar states are the longitudinal W in the high-energy limit.
HOT_CHARGED = ((.5, 1., 6), (.5, 2/3, 18), (.5, 1/3, 18),
               (1, 1., 2), (0, 1., 1))
HOT_NEUTRAL = ((.5, 6), (1, 20), (0, 2))


def hot_currents(Z, *, nodes=64, modes=7, tail=36.):
    """Hot, weak-metric-charge test-field model. Time units GM/c^3.

    Returns the emitted charge, charge jump second moment, number, energy,
    and squared momentum flux. Uses independent emissions at the pre-jump
    charge and includes charged transmission at both signs of the potential.
    """
    @lru_cache(None)
    def moments(s, g):
        return emission_moments(s, coupling=g, nodes=nodes, modes=modes, tail=tail)
    emitted = diffusion = 0.
    total = sum(n*moments(s, 0.) for s, n in HOT_NEUTRAL)
    for s, q, n in HOT_CHARGED:
        plus = moments(s, q*alpha*Z)
        minus = moments(s, -q*alpha*Z)
        emitted += q*n*(plus[0]-minus[0])
        diffusion += q*q*n*(plus[0]+minus[0])
        total += n*(plus+minus)
    return emitted, diffusion, *total


def _standard_model_fluxes(mass, Z, *, nodes=48, modes=7, tail=32.,
                            massless_below=.01, rtol=3e-9, charged_only=False):
    """Finite-mass free-field Standard Model in a quasistatic RN exterior.

    Returns three spectral moments grouped by signed particle charge. Species with
    (rest energy - horizon chemical potential)/kT > tail are omitted on that
    sign. massless_below is the adjustable rest-energy/kT cutoff for the hot
    limit. Setting it to zero integrates each retained massive field. The
    quark masses are free parton inputs. Hadronization and SM radiative
    corrections are outside this model.
    """
    from scipy.constants import physical_constants
    if mass <= 0 or massless_below < 0:
        raise ValueError("Invalid mass or relativistic cutoff.")
    extremal = sqrt(4*pi*epsilon_0*G)*mass/e
    metric = Z/extremal
    if abs(metric) >= 1:
        raise ValueError("The thermal solver requires a subextremal hole.")
    gap = 2*sqrt(1-metric**2)
    horizon = 1+gap/2
    temp = gap/(4*pi*horizon**2)
    to_mu = G*mass/c**3*(1e9*e)/hbar
    electron = physical_constants["electron mass energy equivalent in MeV"][0]/1000
    # n counts states of one sign for charged species, both helicities for
    # each neutral Weyl particle/antiparticle pair, and all neutral bosons.
    species = [(0, 125.1, 0, 1), (1, 0., 0, 18), (1, 91.19, 0, 3),
               (1, 80.38, 1, 3), (.5, 0., 0, 6)]
    species += [(.5, m, 1, 2) for m in (electron, .10566, 1.7769)]
    species += [(.5, m, 2/3, 6) for m in (.0022, 1.275, 172.8)]
    species += [(.5, m, 1/3, 6) for m in (.0047, .095, 4.18)]
    @lru_cache(None)
    def moments(spin, mu, g):
        return emission_moments(spin, mu, g, metric, nodes=nodes, modes=modes,
                                tail=tail, rtol=rtol)
    fluxes = {}
    for spin, rest, q, states in species:
        if charged_only and q == 0:
            continue
        mu = to_mu*rest
        for signed in ((q, -q) if q else (0.,)):
            g = signed*alpha*Z
            if (mu-g/horizon)/temp > tail:
                continue
            if mu and mu/temp < massless_below:
                flux = moments(spin, 0., g)
                if spin == 1:
                    flux = (2*flux + moments(0, 0., g))/3
            else:
                flux = moments(spin, mu, g)
            fluxes[signed] = fluxes.get(signed, 0.) + states*flux
    return fluxes


def standard_model_currents(mass, Z, **quadrature):
    """Charge, charge jump second moment, number, energy and recoil in natural units."""
    fluxes = _standard_model_fluxes(mass, Z, **quadrature)
    return sum(np.r_[q*f[0], q*q*f[0], f] for q, f in fluxes.items())


def charge_distribution(z_limit=24, knots=9, mass=None, **quadrature):
    """Stationary charge law on the free-parton lattice Z=n/3.

    Interpolate single-state rates versus qQ. Reflect jumps that leave the
    finite window and report boundary mass so truncation can be tested.
    """
    from scipy.interpolate import PchipInterpolator
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    if z_limit < 1 or int(3*z_limit) != 3*z_limit or knots < 3:
        raise ValueError("Choose a positive lattice extent and at least three knots.")
    nmax = int(3*z_limit)
    z = np.arange(-nmax, nmax+1)/3
    grid = np.linspace(-z_limit, z_limit, knots)
    if mass is None:
        # Every hot fermion species shares one dimensionless rate curve.
        curves = {s: PchipInterpolator(alpha*grid, [emission_moments(s, coupling=alpha*u,
                              **quadrature)[0] for u in grid]) for s in (0, .5, 1)}
        rates = {}
        for s, charge, n in HOT_CHARGED:
            for q in (charge, -charge):
                rates[q] = rates.get(q, 0.) + n*curves[s](alpha*q*z)
    else:
        # Charge conjugation supplies the negative half of the rate grid.
        samples = [None]*knots
        for i in range(knots//2, knots):
            sample = _standard_model_fluxes(mass, grid[i], charged_only=True, **quadrature)
            samples[i] = sample
            samples[knots-1-i] = {-q: f for q, f in sample.items()}
        rates = {}
        for q in (1., -1., 2/3, -2/3, 1/3, -1/3):
            counts = [sample[q][0] if q in sample else 0. for sample in samples]
            rates[q] = PchipInterpolator(grid, counts)(z)
    state = np.arange(z.size)
    rows, cols, data = [], [], []
    for q, rate in rates.items():
        target = state-round(3*q)
        keep = (target >= 0) & (target < z.size)
        rows.extend([target[keep], state[keep]])
        cols.extend([state[keep], state[keep]])
        data.extend([rate[keep], -rate[keep]])
    generator = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                           shape=(z.size, z.size)).tolil()
    generator[-1, :] = 1.
    rhs = np.zeros_like(z)
    rhs[-1] = 1.
    prob = spsolve(generator.tocsc(), rhs)
    return dict(mean=float(prob@z), variance=float(prob@z**2-(prob@z)**2),
                boundary_layer_mass=float(prob[abs(z)>z_limit-1].sum()))


def charge_balance(Z, x, mass=None, **quadrature):
    """Mass-trim dZ/d(t/M), with fixed E_feed = x*hbar/(8*pi*t_g).

    x uses the Schwarzschild temperature at this mass, including on RN.
    """
    if x <= 0:
        raise ValueError("Feed energy/kT must be positive.")
    if mass is None:
        outgoing, _, _, power, _ = hot_currents(Z, **quadrature)
    else:
        outgoing, _, _, power, _ = standard_model_currents(mass, Z, **quadrature)
    return 8*pi*power/x - outgoing


def fixed_energy_trim(mass, scales, x, *, spin=1, step=1e-4):
    """Linearize a launched-power actuator at fixed energy around a matched mode."""
    if x <= 0 or not 0 < step < 1:
        raise ValueError("Require positive feed energy and log-frequency step.")
    mode = 1 if spin == .5 else int(spin)
    w = x/(8*pi)
    def probability(freq):
        return scatter(spin, mode, freq, rtol=3e-11).absorption
    slope = log(probability(w*exp(step))/probability(w*exp(-step)))/(2*step)
    growth = (scales["delay_parameter"]/scales["delay_s"] +
              scales["power_W"]/(mass*c**2)*slope)
    if __package__:
        from .kugelblitz_control import proportional_gain_window
    else:
        from kugelblitz_control import proportional_gain_window
    capture = probability(w)
    window = proportional_gain_window(growth, scales["delay_s"])
    launch_gains = [gain/capture for gain in window] if window else None
    return dict(launched_mass_gain_interval_per_s=launch_gains, absorbed_fraction=capture, launched_trim_power_W=scales["power_W"]/capture,
                dlog_capture_dlog_mass=slope,
                launched_power_growth_per_s=growth,
                launched_power_delay_parameter=growth*scales["delay_s"])


def architecture_scales(mass, distance, power, number_rate, recoil_rate,
                        mass_growth, *, detected=1., heat_fraction=1.,
                        ship_mass=0., thrust_efficiency=1., charge=1.,
                        electric_field=1e9, magnetic_field=100., trap_radius=1.):
    """Conditional SI boundaries. recoil_rate = d<|Delta p|^2>/dt (all axes).

    Sensor integrates hit positions for one light round trip on an ideal
    spherical shell with uniform detection. Force, work and gravity are
    favorable upper bounds. trap_radius is center to wall.
    """
    if min(mass, distance, power, number_rate, recoil_rate, trap_radius, mass_growth) <= 0:
        raise ValueError("Require positive system scales.")
    if not (0 < detected <= 1 and 0 <= heat_fraction <= 1 and 0 <= thrust_efficiency <= 1):
        raise ValueError("Invalid efficiency.")
    if min(electric_field, magnetic_field, ship_mass) < 0:
        raise ValueError("Invalid field or ship mass.")
    delay = 2*distance/c
    rs = 2*G*mass/c**2
    bc = 1.5*sqrt(3)*rs
    wander = sqrt(recoil_rate*delay**3/3)/mass
    electric_force = abs(charge)*e*electric_field
    work = electric_force*trap_radius
    return dict(
        power_W=power, number_per_s=number_rate, recoil_kg2_m2_s3=recoil_rate,
        delay_s=delay, delay_parameter=mass_growth*delay,
        delay_ceiling_m=c/(2*mass_growth),
        prediction_rms_3d_m=wander, prediction_rms_over_bc=wander/bc,
        recoil_ceiling_m=(3*(mass*bc)**2/recoil_rate)**(1/3)*c/2,
        sensor_axis_crlb_m=distance*sqrt(3/(4*detected*number_rate*delay)),
        wall_flux_W_m2=heat_fraction*power/(4*pi*distance**2),
        acceleration_bound_m_s2=thrust_efficiency*power/(c*(mass+ship_mass)),
        gravity_accel_bound_m_s2=G*ship_mass/distance**2,
        electric_accel_bound_m_s2=electric_force/mass,
        omega_c_rad_s=abs(charge)*e*magnetic_field/mass,
        potential_work_bound_J=work, heating_W=recoil_rate/(2*mass),
        energy_boundary_mean_s=2*mass*work/recoil_rate,
        charge_fraction_extremal=abs(charge)*e/(sqrt(4*pi*epsilon_0*G)*mass),
    )


MOMENT_GRID = Path(__file__).resolve().parents[1] / "docs" / "kugelblitz-primary-moments.csv"


def write_moment_grid(filename):
    """Tabulate the finite-mass neutral spectrum used in the architecture figure."""
    import csv
    if Path(filename).exists():
        raise FileExistsError(filename)
    masses = 10**np.r_[4., 5., 6., np.arange(7., 11.01, .25)]
    rows = []
    for m in masses:
        moments = standard_model_currents(m, 0., nodes=36, modes=6, tail=27., rtol=3e-8)
        rows.append((m, *moments[2:]))
    with open(filename, "x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("mass_kg", "N", "A", "B"))
        writer.writerows(rows)


def moment_curve(grid_path=MOMENT_GRID):
    """Shape-preserving interpolation of log primary moments in log mass."""
    from scipy.interpolate import PchipInterpolator
    table = np.loadtxt(grid_path, skiprows=1, delimiter=",")
    return PchipInterpolator(np.log(table[:, 0]), np.log(table[:, 1:]), extrapolate=False)


def reference_plane(mass, distance, curve):
    """Use finite-mass primary moments and differentiate the interpolated luminosity."""
    if not 1e4 <= mass <= 1e11:
        raise ValueError("The tabulated mass range is 1e4 to 1e11 kg.")
    number, energy, squared = np.exp(curve(log(mass)))
    tg = G*mass/c**3
    power = hbar*energy/tg**2
    growth = (2-curve(log(mass), nu=1)[1])*power/(mass*c**2)
    return architecture_scales(mass, distance, power, number/tg, hbar**2*squared/(c**2*tg**3),
                               growth, ship_mass=mass, charge=4.)


def spectral_point(mass, distance, *, derivative_step=.002, **quadrature):
    """SI recoil and mass-control scales using finite-mass primary spectra."""
    if not 0 < derivative_step < 1:
        raise ValueError("Require a positive relative mass step below unity.")
    _, _, number, energy, squared = standard_model_currents(mass, 0., **quadrature)
    def loss(m):
        power_coefficient = standard_model_currents(m, 0., **quadrature)[3]
        return hbar*c**4/G**2*power_coefficient/m**2
    delta = mass*derivative_step
    growth = (loss(mass-delta)-loss(mass+delta))/(2*delta)
    tg = G*mass/c**3
    return architecture_scales(mass, distance, hbar*energy/tg**2, number/tg,
                               hbar**2*squared/(c**2*tg**3), growth,
                               ship_mass=mass, charge=4.)


def draw_plane(filename, grid_path=MOMENT_GRID):
    """Illustrative boundaries for fixed assumptions specified in the figure."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogLocator
    masses = np.geomspace(1e4, 1e11, 240)
    distance = np.geomspace(.01, 1e5, 180)
    curve = moment_curve(grid_path)
    rows = [reference_plane(m, 1., curve) for m in masses]
    def column(key):
        return np.array([r[key] for r in rows])
    flux_limit = 1e8
    d_heat = np.sqrt(column("wall_flux_W_m2")/flux_limit)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.8), sharex=True, sharey=True,
                             layout="constrained")
    for ax in axes:
        ax.set(xscale="log", yscale="log", xlim=(1e4, 1e11), ylim=(.01, 1e5),
               xlabel="Hole mass (kg)")
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=5))
        ax.grid(True, which="major", color="#d4dadf", linewidth=.6, zorder=0)
        ax.axhline(32186.88, color="#737373", linestyle=":", linewidth=1.)
    axes[0].set_ylabel("Standoff (m)")
    accel = .2*9.80665
    ax = axes[0]
    ax.set_title("Unfed · gravitational coupling")
    boundary = np.sqrt(G*masses/accel)
    ax.plot(masses, boundary, color="#27519a", label="Gravity ceiling")
    can_thrust = column("acceleration_bound_m_s2") >= accel
    cutoff = np.interp(np.log(accel), np.log(column("acceleration_bound_m_s2")[::-1]),
                       np.log(masses[::-1]))
    ax.axvline(np.exp(cutoff), color="#7b4792", label="Radiation thrust ceiling")
    ax.fill_between(masses, .01, np.maximum(.01, boundary), where=can_thrust,
                    color="#d9e6f6", label="Both force bounds pass")
    ax.plot(masses, d_heat, "--", color="#a64528", label="Wall heat floor")
    ax = axes[1]
    ax.set_title("Neutral · centered feed")
    dx = column("recoil_ceiling_m")
    dm = column("delay_ceiling_m")
    ax.plot(masses, dm, color="#7b4792", label="Proportional delay ceiling")
    ax.plot(masses, dx, color="#27519a", label="RMS offset equals capture radius")
    ax.plot(masses, d_heat, "--", color="#a64528", label="Wall heat floor")
    ax.fill_between(masses, d_heat, np.minimum(dx, dm), where=d_heat<np.minimum(dx, dm),
                    color="#dcebdc", label="Three specified cuts pass")
    ax = axes[2]
    ax.set_title("Charged · recoil impulse")
    required = np.sqrt(column("recoil_kg2_m2_s3")[None, :]/(2*distance[:, None]/c))/(e*1e9)
    contour = ax.contour(masses, distance, np.log10(required), levels=[0, 2, 4, 6, 8, 10, 12, 14],
                         colors="#27519a", linewidths=1.2)
    midpoints = []
    for segments in contour.allsegs:
        for segment in segments:
            visible = segment[(segment[:, 0] > 2e4) & (segment[:, 0] < 6e10)
                              & (segment[:, 1] > .08) & (segment[:, 1] < 3e4)]
            if len(visible):
                midpoints.append(visible[len(visible)//2])
                break
    ax.clabel(contour, manual=midpoints, fmt=lambda k: f"$10^{{{int(k)}}}$", fontsize=8)
    ax.plot(masses, d_heat, "--", color="#a64528", label="Wall heat floor")
    ax.plot([], [], color="#27519a", label="Required charge |Z|")
    for ax in axes:
        ax.legend(loc="lower right", fontsize=7.2, framealpha=.95)
    fig.suptitle("Black-hole propulsion bounds at equal hull and hole mass\n"
                 "0.2 g thrust target  ·  100 MW/m² heat ceiling  ·  1 GV/m electric field  ·  dotted line at 20 miles",
                 fontsize=12)
    fig.savefig(filename, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_subparsers(dest="command", required=True)
    group.add_parser("thresholds")
    grid = group.add_parser("spectrum-grid", help="recompute the neutral primary moment table")
    grid.add_argument("filename", help="new CSV file")
    plane = group.add_parser("plane", help="plot the reference architecture boundaries")
    plane.add_argument("filename")
    point = group.add_parser("point", help="finite-mass spectral and control scales in SI")
    point.add_argument("mass", type=float)
    point.add_argument("distance", type=float)
    point.add_argument("--dipole-x", type=float, help="also linearize fixed-energy photon feeding at E/kT")
    point.add_argument("--finite-sm", action="store_true",
                       help="use finite-mass spectra and differentiate their mass-loss rate")
    group.add_parser("powers")
    law = group.add_parser("stationary", help="unfed free-field charge distribution")
    law.add_argument("--mass-kg", type=float)
    balance = group.add_parser("balance", help="root of constant-mass positive-feed charge drift")
    balance.add_argument("x", type=float, help="absorbed energy/kT")
    balance.add_argument("lo", type=float, help="lower charge bracket")
    balance.add_argument("hi", type=float, help="upper charge bracket")
    balance.add_argument("--mass-kg", type=float)
    group.add_parser("independent", help="compare the two radial solvers at the thresholds")
    rate = group.add_parser("charge", help="hot test-field charge and energy flux")
    rate.add_argument("Z", type=float)
    rate.add_argument("--mass-kg", type=float, help="integrate finite-mass free SM fields")
    cross = group.add_parser("cross-section", help="plane-wave absorption area in units of r_g squared")
    cross.add_argument("spin", type=float)
    cross.add_argument("w", type=float)
    cross.add_argument("--mu", type=float, default=0.)
    cross.add_argument("--modes", type=int, default=10)
    aperture = group.add_parser("aperture", help="axially symmetric Gaussian-angle pupil")
    aperture.add_argument("spin", type=float)
    aperture.add_argument("x", type=float, help="energy/kT")
    aperture.add_argument("half_angle", type=float, help="radians")
    aperture.add_argument("--modes", type=int, default=12)
    mode = group.add_parser("mode")
    mode.add_argument("spin", type=float)
    mode.add_argument("label", type=int)
    mode.add_argument("w", type=float)
    mode.add_argument("--mu", type=float, default=0.)
    mode.add_argument("--coupling", type=float, default=0.)
    mode.add_argument("--metric-charge", type=float, default=0.)
    args = parser.parse_args()
    if args.command == "spectrum-grid":
        write_moment_grid(args.filename)
    elif args.command == "plane":
        draw_plane(args.filename)
    elif args.command == "point":
        if args.finite_sm:
            scales = spectral_point(args.mass, args.distance)
        else:
            scales = reference_plane(args.mass, args.distance, moment_curve())
        if args.dipole_x is not None:
            scales.update(fixed_energy_trim(args.mass, scales, args.dipole_x))
        print(json.dumps(scales, indent=2, allow_nan=False))
    elif args.command == "cross-section":
        mode_sum = angular_sum(args.spin, args.w, args.mu, modes=args.modes)
        print(pi*mode_sum/((args.w-args.mu)*(args.w+args.mu)))
    elif args.command == "aperture":
        edge = 2*np.sin(args.half_angle/2)**2
        lower, upper = cap_absorption(args.spin, args.x/(8*pi), args.half_angle,
                                      lambda u: np.exp(-(1-u)/edge), args.modes)
        print(json.dumps(dict(retained_capture=lower, upper_with_missing_norm=upper)))
    elif args.command == "mode":
        print(scatter(args.spin, args.label, args.w, args.mu, args.coupling, args.metric_charge))
    elif args.command == "charge":
        print("emitted charge, jump variance rate, number, power, squared momentum")
        currents = (hot_currents(args.Z) if args.mass_kg is None else
                    standard_model_currents(args.mass_kg, args.Z))
        print(*currents)
    elif args.command == "stationary":
        print(charge_distribution(mass=args.mass_kg))
    elif args.command == "balance":
        print(brentq(lambda z: charge_balance(z, args.x, args.mass_kg), args.lo, args.hi,
                     xtol=1e-6))
    elif args.command == "powers":
        print("spin     M Ndot          M^2 power       M^3 recoil")
        for s in (0, .5, 1, 2):
            print(s, *emission_moments(s, nodes=80, modes=8, tail=40.))
    else:
        for s in (0, .5, 1, 2):
            for fraction in (.5, .9):
                x = matched_threshold(s, fraction)
                print(f"s={s:g}  P={fraction:.1f}  E/kT={x:.10f}", flush=True)
                if args.command == "independent":
                    label = 1 if s == .5 else int(s)
                    alt = independent_massless(s, label, x/(8*pi))
                    if max(alt.flux_error, abs(alt.absorption-fraction)) > 1e-12:
                        raise ArithmeticError(alt)


if __name__ == "__main__":
    main()
