"""Generate reflection-even axisymmetric Cartesian BSSN and ADM diagnostic kernels.

Components refer to Cartesian bases at y=0. Rotational covariance supplies every
off-plane derivative, including the derivatives of components that vanish there.
"""

from functools import lru_cache
from pathlib import Path
import re

import sympy as s
from nrpy.equations.general_relativity.BSSN_RHSs import BSSN_RHSs
from nrpy.equations.general_relativity.BSSN_quantities import BSSN_quantities
from nrpy.equations.general_relativity.BSSN_constraints import BSSN_constraints
from nrpy.equations.general_relativity.BSSN_to_ADM import BSSN_to_ADM

I = range(3)
pairs = [(0, 0), (0, 2), (1, 1), (2, 2)]
fields = ["cf", "trK", "alpha", "phi", "chi", "p", "q"]
fields += [f"{b}{i}" for b in ("vetU", "betU", "lambdaU") for i in (0, 2)]
fields += [f"{b}{i}{j}" for b in ("hDD", "aDD") for i, j in pairs]
x, z, coupling, shock = s.symbols("x z coupling shock")
S = s.Symbol


def rotation(base, inds):
    """Generator J acting on the Cartesian tensor slots."""
    terms = []
    for pos, i in enumerate(inds):
        if i in (0, 1):
            new = list(inds)
            new[pos] = 1 - i
            terms.append((2 * i - 1, tuple(sorted(new))))
    return terms


@lru_cache(None)
def derivative(base, inds, axes):
    name = base + "".join(map(str, inds))
    if (inds.count(1) + axes.count(1)) % 2:
        return s.Integer(0)
    if 1 not in axes:
        if name not in fields:
            raise ValueError(name)
        tag = "".join("xz"[a // 2] for a in axes)
        return S(name + ("_" + tag if tag else ""))
    j = rotation(base, inds)
    if axes == (1, 1):
        jj = sum(c * d * derivative(base, k, ()) for c, t in j for d, k in rotation(base, t))
        return derivative(base, inds, (0,)) / x + jj / x**2
    rest = tuple(a for a in axes if a != 1)
    first = sum(c * derivative(base, t, rest) for c, t in j) / x
    if rest == (0,):
        first -= sum(c * derivative(base, t, ()) for c, t in j) / x**2
    return first


@lru_cache(None)
def reduce_symbol(sym):
    name = str(sym)
    m = re.fullmatch(
        r"(hDD|aDD|vetU|betU|lambdaU|cf|alpha|trK|phi|chi|p|q)(?:_(?:dupD|dDD|dD))?(\d*)", name
    )
    if m is None:
        if name in {"x", "z", "coupling", "shock"}:
            return sym
        raise ValueError(f"Unexpected NRPy symbol {name}")
    b, digits = m.groups()
    rank = 2 if b.endswith("DD") else int(b.endswith("U"))
    ij = tuple(map(int, digits[:rank]))
    axes = tuple(sorted(map(int, digits[rank:])))
    return derivative(b, ij, axes)


def reduce_expr(e):
    e = s.sympify(e)
    return e.xreplace({a: reduce_symbol(a) for a in e.free_symbols})


def emit(out, expressions, reduce=True):
    if reduce:
        expressions = {n: reduce_expr(e) for n, e in expressions.items()}
    tmp, vals = s.cse(list(expressions.values()), symbols=s.numbered_symbols("t"), order="none")
    with out.open("w") as f:
        syms = set().union(*(e.free_symbols for e in expressions.values()))
        for name in sorted(set(map(str, syms))):
            root, _, suffix = name.partition("_")
            if root in fields:
                op = {"": "U", "x": "DX", "z": "DZ", "xx": "DXX", "xz": "DXZ", "zz": "DZZ"}[suffix]
                print(f"const double {name} = {op}(F_{root});", file=f)
        for name, expr in tmp:
            print(f"const double {name} = {s.ccode(expr)};", file=f)
        for name, expr in zip(expressions, vals):
            print(f"{name} = {s.ccode(expr)};", file=f)


def generate(directory):
    from importlib.metadata import version

    if version("nrpy") != "2.2026.10":
        raise RuntimeError("Use nrpy==2.2026.10 to reproduce the kernels")
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    b = BSSN_quantities["Cartesian"]
    rhs = BSSN_RHSs["Cartesian"]
    con = BSSN_constraints["Cartesian"]
    adm = BSSN_to_ADM("Cartesian")
    alpha, K = b.alpha, b.trK
    inv = [[b.exp_m4phi * b.gammabarUU[i][j] for j in I] for i in I]
    phi, chi, p, q = s.symbols("phi chi p q")
    V = coupling * phi**2 * chi**2

    def raw_grad(field, axis):
        n = str(field)
        base = n.rstrip("0123456789")
        return S(f"{base}_dD{n[len(base):]}{axis}")

    grad = lambda field: [raw_grad(field, i) for i in I]
    a, c = grad(phi), grad(chi)
    stress = [[a[i] * a[j] - c[i] * c[j] for j in I] for i in I]
    trace = sum(inv[i][j] * stress[i][j] for i in I for j in I)
    pi2 = p * p - q * q
    rho = (pi2 + trace) / 2 + V
    jcov = [-p * a[i] + q * c[i] for i in I]
    beta = b.betaU

    def adv(field):
        return sum(u * v for u, v in zip(beta, grad(field)))

    evolution = {
        "cf": rhs.cf_rhs,
        "trK": rhs.trK_rhs + 8 * s.pi * alpha * (pi2 - V),
        "alpha": adv(alpha) - (shock * (alpha**2 + 1) + (1 - shock) * 2 * alpha) * K,
    }
    for i in (0, 2):
        lname, shift, driver = (f"{tag}{i}" for tag in ("lambdaU", "vetU", "betU"))
        connection = rhs.lambda_rhsU[i] - 16 * s.pi * alpha * sum(
            b.gammabarUU[i][j] * jcov[j] for j in I
        )
        evolution[lname] = connection
        evolution[shift] = adv(shift) + s.Rational(3, 4) * S(driver)
        evolution[driver] = adv(driver) + connection - adv(lname) - S(driver)
    for i, j in pairs:
        evolution[f"hDD{i}{j}"] = rhs.h_rhsDD[i][j]
        evolution[f"aDD{i}{j}"] = rhs.a_rhsDD[i][j] - 8 * s.pi * alpha * (
            b.exp_m4phi * stress[i][j] - b.gammabarDD[i][j] * trace / 3
        )
    for field, mom, force in ((phi, p, -s.diff(V, phi)), (chi, q, s.diff(V, chi))):
        lap = sum(
            inv[i][j]
            * (
                S(f"{field}_dDD{min(i,j)}{max(i,j)}")
                - sum(adm.GammaUDD[k][i][j] * grad(field)[k] for k in I)
            )
            for i in I
            for j in I
        )
        evolution[str(field)] = adv(field) + alpha * mom
        evolution[str(mom)] = (
            adv(mom)
            + alpha * (lap + K * mom + force)
            + sum(inv[i][j] * grad(alpha)[i] * grad(field)[j] for i in I for j in I)
        )
    emit(out / "evolve.inc", {f"R(F_{f})": evolution[f] for f in fields})
    # Direct ADM Ricci for Weyl and H, independent of the evolved connection.
    g = adm.gammaDD
    G = adm.GammaUDD
    dg, ddg = adm.gammaDDdD, adm.gammaDDdDD

    def ric(i, j):
        return sum(
            inv[k][l]
            * (
                (ddg[l][i][k][j] + ddg[k][j][i][l] - ddg[i][j][k][l] - ddg[k][l][i][j]) / 2
                + sum(
                    g[m][n] * (G[m][i][l] * G[n][j][k] - G[m][i][j] * G[n][k][l])
                    for m in I
                    for n in I
                )
            )
            for k in I
            for l in I
        )

    ricci = {(i, j): reduce_expr(ric(i, j)) for i, j in pairs}
    # On the meridian the real polarization completely specifies this reflection-even spacetime.
    # Outward spatial normal and unit theta/azimuth tangent on the coordinate sphere.
    geom = lambda v: s.Matrix(v).applyfunc(reduce_expr)
    gi, gd, kd = geom(inv), geom(g), geom(adm.KDD)
    normal = s.Matrix([x, 0, z])
    er = gi * normal / s.sqrt((normal.T * gi * normal)[0])
    tangent = s.Matrix([z, 0, -x])
    et = tangent / s.sqrt((tangent.T * gd * tangent)[0])
    ep = s.Matrix([0, 1 / s.sqrt(gd[1, 1]), 0])
    E = s.zeros(3)
    for i, j in pairs:
        E[i, j] = E[j, i] = (
            ricci[i, j] + K * kd[i, j] - (kd * gi * kd)[i, j] - 4 * s.pi * reduce_expr(stress[i][j])
        )

    def dk(i, j, k):
        return reduce_expr(
            adm.KDDdD[i][j][k]
            - sum(G[m][k][i] * adm.KDD[m][j] + G[m][k][j] * adm.KDD[i][m] for m in I)
        )

    # k=(n-er)/sqrt(2); convention Psi4=C(k,mbar,k,mbar). Codazzi with K=-L_n g/2.
    magnetic = sum(
        er[i] * (et[j] * et[k] - ep[j] * ep[k]) * (dk(j, k, i) - dk(i, k, j))
        for i in I
        for j in I
        for k in I
    )
    psi4 = ((et.T * E * et)[0] - (ep.T * E * ep)[0] - magnetic) / 2
    H = (
        sum(gi[i, j] * val * (1 if i == j else 2) for (i, j), val in ricci.items())
        + K * K
        - ((gi * kd) ** 2).trace()
        - 16 * s.pi * reduce_expr(rho)
    )
    Vp = geom(jcov)
    jp = gi * Vp
    normal /= s.sqrt(x * x + z * z)
    sqrtg = s.sqrt(gd.det())

    def energy(field, mom):
        v = geom(grad(field))
        return (mom * mom + (v.T * gi * v)[0]) / 2

    diagnostics = {
        "H": H,
        "Mx": reduce_expr(con.MU[0]) - 8 * s.pi * jp[0],
        "Mz": reduce_expr(con.MU[2]) - 8 * s.pi * jp[2],
        "weyl": psi4,
        "dv": sqrtg,
        "epos": energy(phi, p),
        "eneg": energy(chi, q),
        "inter": V,
        "jz": Vp[2],
    }
    # Landau-Lifshitz 4-momentum and energy dipole via the superpotential on a sphere.
    Q = gd.det() * gi
    # Compute off-plane derivatives before reducing zero components.
    rawQ = s.Matrix(adm.gammaUU) * adm.detgamma

    def diff_raw(expr, k):
        return sum(s.diff(expr, v) * raw_grad(v, k) for v in expr.free_symbols)

    divQ = s.Matrix([sum(reduce_expr(diff_raw(rawQ[i, j], j)) for j in I) for i in I])
    divB = s.Matrix(
        [
            sum(reduce_expr(diff_raw(beta[2] * rawQ[i, j] - beta[j] * rawQ[i, 2], j)) for j in I)
            for i in I
        ]
    )
    gdot = geom(
        [
            [
                -2 * alpha * adm.KDD[i][j]
                + sum(
                    beta[k] * dg[i][j][k]
                    + g[k][j] * grad(f"vetU{k}")[i]
                    + g[k][i] * grad(f"vetU{k}")[j]
                    for k in I
                )
                for j in I
            ]
            for i in I
        ]
    )
    Qdot = gd.det() * ((gi * gdot).trace() * gi - gi * gdot * gi)
    diagnostics.update(
        llE=-(normal.T * divQ)[0] / (16 * s.pi),
        llP=(normal.T * (Qdot[:, 2] + divB))[0] / (16 * s.pi),
        llD=(normal.T * (Q[:, 2] - s.Matrix([0, 0, 1]) - z * divQ))[0] / (16 * s.pi),
    )
    emit(out / "measure.inc", {f"R(D_{k})": v for k, v in diagnostics.items()}, False)
    enums = lambda prefix, fs: ", ".join(prefix + i for i in fs)
    (out / "fields.h").write_text(
        "enum {" + enums("F_", fields) + ", NF};\nenum {" + enums("D_", diagnostics) + ", ND};\n"
    )
    (out / "layout.txt").write_text(" ".join(fields) + "\n" + " ".join(diagnostics) + "\n")
