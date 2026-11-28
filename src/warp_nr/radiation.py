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
    colors = ["#007388", "#a74612", "#564180"]
    fig, axes = plt.subplots(3, 2, figsize=(10, 9.5), layout="constrained")
    for case, color in zip(CASES, colors):
        g = data[case, 200, "shock", 8.0]
        t = g["t"]
        axes[0, 0].plot(t, g["z_plus"] - g["z_plus"][0], label=case, color=color)
        axes[0, 1].semilogy(t, g["core_plus"], color=color)
        axes[1, 0].plot(t - 8, 8 * g["psi20"], color=color)
        axes[1, 1].plot(t - 8, 8 * g["psi30"], color=color)
        axes[2, 0].plot(t - 8, g["mat_Pdot"], color=color)
        axes[2, 1].plot(t - 8, g["gw_Pdot"], color=color)
    labels = [
        r"Positive field centroid $z_+(t)-z_+(0)$",
        r"Positive field energy fraction inside $r<3$",
        r"$R\,\Psi_4^{20}$",
        r"$R\,\Psi_4^{30}$",
        r"Scalar momentum flux $dP^z/dt$",
        r"GW momentum flux $dP^z/dt$",
    ]
    for i, (a, label) in enumerate(zip(axes.flat, labels)):
        a.set_title(label, fontsize=11, loc="left")
        a.set_xlabel("Coordinate time" if i < 2 else "Retarded time t − R  (R = 8)")
        a.grid(alpha=0.2)
        if i > 1:
            a.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    axes[0, 0].legend(frameon=False)
    fig.savefig(dest / "release-and-radiation.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(10, 6.5), layout="constrained")
    asym = infinity(data, "positive", 240, (10, 12, 14, 16), 1)
    for radius, color in zip((8, 12, 16), colors):
        g = data["positive", 240, "shock", float(radius)]
        u = g["t"] - radius - 2 * MASS["positive"] * np.log(radius / 10)
        for axis, mode in zip(axes[0], ("psi20", "psi30")):
            axis.plot(u, radius*g[mode], label=f"R = {radius}", color=color, lw=1.2)
    for axis, mode in zip(axes[0], ("20", "30")):
        axis.plot(asym["u"], asym["rpsi"+mode], "--", label="Extrapolated", color="black", lw=1)
        axis.set_title(r"$R\,\Psi_4^{"+mode+r"}$", loc="left")
        axis.set_xlim(-5, 4)
        axis.set_xlabel("Retarded time")
    axes[0, 0].legend(frameon=False, ncol=2, fontsize=8)
    for n, color in zip((128, 160, 200), colors):
        g = data["positive", n, "shock", 8.]
        for axis, charge in zip(axes[1], ("E", "P")):
            axis.plot(g["t"], g["balance_"+charge], label=f"{n} × {2*n}", color=color)
    for axis, label in zip(axes[1], ("Energy", "Axial momentum")):
        axis.set_title(label+" balance defect at R = 8", loc="left")
        axis.set_xlabel("Coordinate time")
    axes[1, 0].legend(frameon=False, fontsize=8)
    for axis in axes.flat:
        axis.grid(alpha=.2)
        axis.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    fig.savefig(dest / "extraction-and-balance.png", dpi=150)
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
