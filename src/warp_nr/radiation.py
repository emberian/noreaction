"""Collect Cauchy diagnostics and extrapolate radiation at fixed retarded time."""

import argparse
import csv
import gzip
import json
from math import sqrt, pi
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

CASES = ("positive", "screened", "pulse")
MASS = dict(positive=0.009275799076347515, screened=0.0, pulse=0.005004628172737034)


def collect(directory, destination):
    writer = None
    with gzip.open(destination, "wt", newline="") as dest:
        for path in sorted(directory.glob("*.csv")):
            meta = json.loads(path.with_suffix(".json").read_text())
            info = {k: meta[k] for k in ("case", "nr_evol", "length", "gauge", "h", "dt")}
            with path.open() as src:
                rows = csv.DictReader(src)
                times = []
                initial = {}
                for row in rows:
                    # Early output also recorded auxiliary mixed-index currents.
                    # The published matter ledger uses |g| T^{ai} in every run.
                    if "ll_mat_Edot" in row:
                        for charge in ("E", "P"):
                            for suffix in ("dot", "out"):
                                name = "mat_" + charge + suffix
                                row[name] = row.pop("ll_" + name)
                    for charge in ("E", "P"):
                        enclosed = float(row[charge + "_LL"])
                        key = row["radius"], charge
                        if row["t"] == "0.0":
                            initial[key] = enclosed
                        row["balance_" + charge] = (
                            enclosed - initial[key]
                            + float(row["mat_" + charge + "out"])
                            + float(row["ll_grav_" + charge + "out"])
                        )
                    full = dict(**info, **row)
                    if writer is None:
                        writer = csv.DictWriter(dest, fieldnames=list(full))
                        writer.writeheader()
                    writer.writerow(full)
                    times.append(float(row["t"]))
            if (
                len(times) != len(meta["radii"]) * (1 + round(meta["end"] / meta["cadence"]))
                or max(times) != meta["end"]
            ):
                raise ValueError(f"Incomplete time series in {path.name}")


def read_series(path):
    groups = {}
    with gzip.open(path, "rt") as handle:
        for row in csv.DictReader(handle):
            key = (row.pop("case"), int(row.pop("nr_evol")), row.pop("gauge"), float(row["radius"]))
            group = groups.setdefault(key, {k: [] for k in row})
            for k, v in row.items():
                group[k].append(float(v))
    return {k: {j: np.asarray(a) for j, a in v.items()} for k, v in groups.items()}


def infinity(series, case, nr, radii, degree, start=-5.0, stop=4.0, stride=0.0625):
    """Polynomial in 1/R at fixed u, with unit-sphere news harmonic normalization."""
    u = np.arange(start, stop + stride / 2, stride)
    radial = np.asarray(radii, dtype=float)
    if len(radial) < degree + 1:
        raise ValueError("Too few worldtubes for the requested radial order")
    weights = np.polynomial.polynomial.polyvander(1 / radial, degree)
    intercept = np.linalg.pinv(weights)[0]

    def extrap(column, scale=False):
        samples = []
        for radius in radial:
            group = series[case, nr, "shock", radius]
            t = u + radius + 2 * MASS[case] * np.log(radius / 10)
            if min(t) < group["t"][0] or max(t) > group["t"][-1]:
                raise ValueError("Worldtubes do not cover the same retarded times")
            samples.append(CubicSpline(group["t"], group[column])(t) * (radius if scale else 1))
        return intercept @ np.asarray(samples)

    out = dict(
        u=u,
        mat_Edot=extrap("mat_Edot"),
        mat_Pdot=extrap("mat_Pdot"),
        energy=extrap("E_LL"),
        momentum=extrap("P_LL"),
    )
    news = {}
    for l in range(2, 9):
        curvature = extrap(f"psi{l}0", True)
        out[f"rpsi{l}0"] = curvature
        news[l] = cumulative_simpson(curvature, x=u, initial=0)
    out["gw_Edot"] = sum(n * n for n in news.values()) / (16 * pi)

    def cross(l):
        c = sqrt(((l + 1) ** 2 - 4) / ((2 * l + 1) * (2 * l + 3)))
        return 2 * c * news[l] * news[l + 1] / (16 * pi)

    out["gw_Pdot23"] = cross(2)
    out["gw_Pdot"] = sum(cross(l) for l in range(2, 8))
    for name in ("mat_E", "mat_P", "gw_E", "gw_P"):
        out[name + "out"] = cumulative_simpson(out[name + "dot"], x=u, initial=0)
    out["gw_P23out"] = cumulative_simpson(out["gw_Pdot23"], x=u, initial=0)
    for charge, name in (("E", "energy"), ("P", "momentum")):
        out["balance_" + charge] = (
            out[name] - out[name][0] + out["mat_" + charge + "out"] + out["gw_" + charge + "out"]
        )
    return out


def tables(path, dest):
    s = read_series(path)
    with (dest / "bondi.csv").open("w", newline="") as f:
        writer = None
        for case in CASES:
            nr = 240 if case == "positive" else 200
            fits = (
                [([10, 12, 14, 16], 1), ([10, 12, 14, 16], 2), ([12, 14, 16], 1)]
                if nr == 240
                else [([6, 8, 10], 1), ([6, 8, 10], 2), ([8, 10], 1)]
            )
            for radii, order in fits:
                result = infinity(s, case, nr, radii, order)
                for vs in zip(*result.values()):
                    row = dict(
                        case=case,
                        radii="/".join(map(str, radii)),
                        order=order,
                        **dict(zip(result, vs)),
                    )
                    if writer is None:
                        writer = csv.DictWriter(f, fieldnames=row)
                        writer.writeheader()
                    writer.writerow(row)
    with (dest / "convergence.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "case",
                "radius",
                "quantity",
                "rms_coarse",
                "rms_medium",
                "rms_fine",
                "rms_coarse_medium",
                "rms_medium_fine",
                "self_order",
            ]
        )
        for case in CASES:
            for radius in (6.0, 8.0, 10.0):
                g = [s[case, n, "shock", radius] for n in (128, 160, 200)]
                for key in (
                    "H_rms",
                    "M_rms",
                    "psi20",
                    "psi30",
                    "z_plus",
                    "P_LL",
                    "balance_E",
                    "balance_P",
                    "gw_Edot",
                    "gw_Pdot",
                    "mat_Pdot",
                ):
                    coarse, mid, fine = (v[key] for v in g)
                    rms = lambda x: np.sqrt(np.mean(x * x))
                    cm, mf = rms(coarse - mid), rms(mid - fine)
                    writer.writerow(
                        [
                            case,
                            radius,
                            key,
                            rms(coarse),
                            rms(mid),
                            rms(fine),
                            cm,
                            mf,
                            np.log(cm / mf) / np.log(1.25),
                        ]
                    )


def figure(path, dest):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    data = read_series(path)
    colors = dict(positive="#007388", screened="#a74612", pulse="#564180")
    labels_case = dict(
        positive="Positive",
        screened=r"Screened ($M_{\mathrm{ADM}}=0$)",
        pulse=r"Pulse ($P_z^{\mathrm{ADM}}=0$)",
    )
    fig, axes = plt.subplots(3, 2, figsize=(12.2, 10.6), layout="constrained")

    ax = axes[0, 0]
    for case in CASES:
        g = data[case, 200, "shock", 8.0]
        t = g["t"]
        ax.plot(t, g["z_plus"] - g["z_plus"][0], color=colors[case], lw=1.6, label=labels_case[case])
        ax.plot(t, g["z_minus"] - g["z_minus"][0], "--", color=colors[case], lw=1.2, alpha=0.85)
    gw = data["positive", 240, "shock", 8.0]
    ax.plot(
        gw["t"],
        gw["z_plus"] - gw["z_plus"][0],
        ":",
        color=colors["positive"],
        lw=1.3,
        label="Positive wide ($L=48$)",
    )
    ax.set_title(r"Sector centroids $\Delta z_+$ (solid) and $\Delta z_-$ (dashed)", fontsize=10.5, loc="left")
    ax.set_xlabel("Coordinate time $t$")
    ax.set_ylabel(r"Centroid shift $\Delta z$")
    ax.legend(frameon=False, fontsize=8, loc="lower left")

    ax = axes[0, 1]
    for case in CASES:
        g = data[case, 200, "shock", 8.0]
        t = g["t"]
        ax.semilogy(
            t,
            np.maximum(g["core_plus"], 1e-13),
            color=colors[case],
            lw=1.6,
            label=f"{case.capitalize()} $\\phi$",
        )
        ax.semilogy(t, np.maximum(g["core_minus"], 1e-13), "--", color=colors[case], lw=1.2, alpha=0.85)
    ax.set_ylim(1e-11, 2.0)
    ax.set_title(
        r"Core energy fraction inside $r<3$: $\phi$ (solid), $\chi$ (dashed)", fontsize=10.5, loc="left"
    )
    ax.set_xlabel("Coordinate time $t$")
    ax.set_ylabel("Retained fraction")
    ax.legend(frameon=False, fontsize=8, loc="lower left")

    ax = axes[1, 0]
    res_styles = [(128, ":", 1.1, 0.75), (160, "--", 1.2, 0.85), (200, "-", 1.5, 1.0)]
    for nr, ls, lw, al in res_styles:
        gp = data["positive", nr, "shock", 8.0]
        gs = data["screened", nr, "shock", 8.0]
        up = gp["t"] - 8.0 - 2 * MASS["positive"] * np.log(8.0 / 10.0)
        us = gs["t"] - 8.0
        lbl_p = f"Pos $N_r={nr}$" if nr in (128, 200) else None
        lbl_s = f"Scr $N_r={nr}$" if nr in (128, 200) else None
        ax.plot(up, 8.0 * gp["psi20"], ls, color=colors["positive"], lw=lw, alpha=al, label=lbl_p)
        ax.plot(us, 8.0 * gs["psi20"], ls, color=colors["screened"], lw=lw, alpha=al, label=lbl_s)
        ax.plot(
            us,
            8.0 * 3.0 * gs["psi30"],
            ls,
            color="#2b5c2f",
            lw=lw,
            alpha=al,
            label=r"$3R\Psi_4^{30}$ Scr ($N_r=200$)" if nr == 200 else None,
        )
    asym_p = infinity(data, "positive", 240, (10, 12, 14, 16), 1)
    asym_s = infinity(data, "screened", 200, (6, 8, 10), 1)
    ax.plot(asym_p["u"], asym_p["rpsi20"], color="black", lw=1.0, ls="-.", label=r"$\mathscr{I}^+$ extrap")
    ax.plot(asym_s["u"], asym_s["rpsi20"], color="black", lw=1.0, ls="-.")
    ax.plot(asym_s["u"], 3.0 * asym_s["rpsi30"], color="black", lw=0.9, ls=":")
    ax.set_xlim(-5.5, 5.5)
    ax.set_title(
        r"$R\Psi_4^{20}$ and $3R\Psi_4^{30}$ across $128,160,200$ grids ($R=8$)", fontsize=10.5, loc="left"
    )
    ax.set_xlabel(r"Retarded time $u$")
    ax.set_ylabel(r"Scaled curvature $R\Psi_4^{\ell 0}$")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    ax.legend(frameon=False, ncol=2, fontsize=7.5, loc="upper right")

    ax = axes[1, 1]
    gs = data["positive", 160, "shock", 8.0]
    gl = data["positive", 160, "log", 8.0]
    t = gs["t"]
    ax.semilogy(t, np.maximum(gs["H_rms"], 1e-11), color="#007388", lw=1.6, label=r"$\mathcal{H}_{\mathrm{rms}}$ shock")
    ax.semilogy(t, np.maximum(gl["H_rms"], 1e-11), "--", color="#a74612", lw=1.3, label=r"$\mathcal{H}_{\mathrm{rms}}$ $1+\log$")
    ax.semilogy(t, np.maximum(gs["M_rms"], 1e-11), color="#564180", lw=1.5, label=r"$\mathcal{M}_{\mathrm{rms}}$ shock")
    ax.semilogy(t, np.maximum(gl["M_rms"], 1e-11), "--", color="#2b5c2f", lw=1.2, label=r"$\mathcal{M}_{\mathrm{rms}}$ $1+\log$")
    dpsi20 = np.maximum(8.0 * np.abs(gs["psi20"] - gl["psi20"]), 1e-12)
    dpsi30 = np.maximum(8.0 * np.abs(gs["psi30"] - gl["psi30"]), 1e-12)
    ax.semilogy(t, dpsi20, color="#222222", lw=1.2, label=r"$R|\Delta\Psi_4^{20}|$")
    ax.semilogy(t, dpsi30, ":", color="#666666", lw=1.2, label=r"$R|\Delta\Psi_4^{30}|$")
    ax.set_ylim(1e-11, 3e-4)
    ax.set_title(
        r"Shock-avoiding vs. $1+\log$ slicing (Positive, $160\times 320$, $R=8$)", fontsize=10.5, loc="left"
    )
    ax.set_xlabel("Coordinate time $t$")
    ax.set_ylabel("RMS residual / Weyl diff.")
    ax.legend(frameon=False, ncol=2, fontsize=7.5, loc="lower left")

    ax = axes[2, 0]
    for case, ls_main in (("screened", "-"), ("positive", "--")):
        g = data[case, 200, "shock", 8.0]
        t = g["t"]
        tag = "Scr" if case == "screened" else "Pos"
        ax.plot(t, g["P_LL"], ls_main, color=colors[case], lw=1.6, label=f"{tag} $P_{{\\mathrm{{LL}}}}(t)$")
        ax.plot(
            t,
            -g["mat_Pout"],
            ":",
            color="#2b5c2f" if case == "screened" else "#1f4e78",
            lw=1.4,
            label=f"{tag} $-P_{{\\mathrm{{mat}}}}^{{\\mathrm{{out}}}}(t)$",
        )
    gs200 = data["screened", 200, "shock", 8.0]
    ax.plot(
        gs200["t"],
        200.0 * gs200["ll_grav_Pout"],
        "-.",
        color="#564180",
        lw=1.2,
        label=r"Scr $200\,P_{\mathrm{LL,grav}}^{\mathrm{out}}$",
    )
    ax.plot(
        gs200["t"],
        200.0 * gs200["gw_Pout"],
        "-",
        color="#222222",
        lw=1.1,
        label=r"Scr $200\,P_{\mathrm{GW}}^{\mathrm{out}}$",
    )
    ax.set_title(r"Finite-sphere $z$-momentum ledger ($R=8$, $200\times 400$)", fontsize=10.5, loc="left")
    ax.set_xlabel("Coordinate time $t$")
    ax.set_ylabel("Axial momentum")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    ax.legend(frameon=False, ncol=2, fontsize=7.5, loc="upper left")

    ax = axes[2, 1]
    grid_colors = {128: "#a74612", 160: "#564180", 200: "#007388"}
    for nr in (128, 160, 200):
        gs = data["screened", nr, "shock", 8.0]
        gp = data["positive", nr, "shock", 8.0]
        ax.plot(gs["t"], gs["balance_P"], color=grid_colors[nr], lw=1.5, label=f"Scr {nr}×{2*nr}")
        ax.plot(gp["t"], gp["balance_P"], "--", color=grid_colors[nr], lw=1.1, alpha=0.85, label=f"Pos {nr}×{2*nr}")
    ax.set_title(
        r"Momentum balance defect $\Delta P_{\mathrm{LL}}+P_{\mathrm{mat}}^{\mathrm{out}}+P_{\mathrm{LL,grav}}^{\mathrm{out}}$ ($R=8$)",
        fontsize=10.5,
        loc="left",
    )
    ax.set_xlabel("Coordinate time $t$")
    ax.set_ylabel("Balance residual")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    ax.legend(frameon=False, ncol=2, fontsize=7.5, loc="upper left")

    for a in axes.flat:
        a.grid(alpha=0.22)
    fig.savefig(dest / "dynamical-warp-summary.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="op", required=True)
    for name in ("collect", "tables", "figure"):
        cmd = sub.add_parser(name)
        cmd.add_argument("source", type=Path)
        cmd.add_argument("destination", type=Path)
    args = p.parse_args()
    if args.op != "collect":
        args.destination.mkdir(parents=True, exist_ok=True)
    {"collect": collect, "tables": tables, "figure": figure}[args.op](args.source, args.destination)
