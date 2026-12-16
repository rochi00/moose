#!/usr/bin/env python3

"""Spatio-temporal convergence study of the low-Mach enthalpy method.

Follows Section 6.1.5 of Thirumalaisamy & Bhalla, Int. J. Multiph. Flow 169
(2023) 104605: simultaneous space/time refinement (dt halved with each grid
doubling, fixed temperature interval), reporting the RMSE of the interface
position x* = s(t) over the whole simulation period and of the temperature
T(x) at a fixed time, against two references: (i) the analytical similarity
solution and (ii) the finest-grid numerical solution (exact cell-average
restriction on the nested factor-2 grids).

Example (shrinkage, paper grid ladder):

  python3 convergence_stefan.py --case shrinkage \\
    --file-bases conv_shrinkage_320 conv_shrinkage_640 \\
                 conv_shrinkage_1280 conv_shrinkage_2560 \\
    --nx 320 640 1280 2560 \\
    --time-steps 4e-4 2e-4 1e-4 5e-5
"""

import argparse
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_stefan_fields import interface_crossing, read_snapshots
from stefan_reference import CASES, interface_state, solve_lambda, temperature


def rmse(errors):
    return math.sqrt(sum(error * error for error in errors) / len(errors))


def restrict_to_coarse(fine_values, coarse_size):
    """Exact finite-volume restriction: average nested fine cells per coarse cell."""
    ratio, remainder = divmod(len(fine_values), coarse_size)
    if remainder:
        raise ValueError(
            f"finest grid ({len(fine_values)} cells) is not a multiple of the "
            f"coarse grid ({coarse_size} cells)"
        )
    return [
        sum(fine_values[index * ratio:(index + 1) * ratio]) / ratio
        for index in range(coarse_size)
    ]


def observed_orders(sizes, errors):
    """Order between successive refinements; None where undefined."""
    orders = []
    for (n0, e0), (n1, e1) in zip(zip(sizes, errors), zip(sizes[1:], errors[1:])):
        if n1 == n0 or e0 is None or e1 is None or e0 <= 0.0 or e1 <= 0.0:
            orders.append(None)
        else:
            orders.append(math.log(e0 / e1) / math.log(n1 / n0))
    return orders


def load_run(file_base, time_step, profile_time):
    liquid_fraction = read_snapshots(
        file_base, "liquid_fraction_profile", "liquid_fraction", time_step
    )
    interface = {
        round(time, 6): interface_crossing(profile)
        for time, profile in liquid_fraction
    }
    snapshot_time, profile = min(
        read_snapshots(file_base, "temperature_profile", "T", time_step),
        key=lambda item: abs(item[0] - profile_time),
    )
    if abs(snapshot_time - profile_time) > 1.0e-6:
        raise ValueError(
            f"{file_base}: no temperature snapshot at t = {profile_time} "
            f"(closest is {snapshot_time})"
        )
    return interface, profile


def plot_panel(axis, sizes, errors, label):
    points = [(n, e) for n, e in zip(sizes, errors) if e is not None and e > 0.0]
    if not points:
        return
    axis.loglog([n for n, _ in points], [e for _, e in points],
                "o--", color="tab:blue", label="Present")
    n0, e0 = points[0]
    guide = [n for n, _ in points]
    axis.loglog(guide, [e0 * n0 / n for n in guide],
                "-", color="tab:orange", label=r"$O(h)$")
    axis.loglog(guide, [e0 * (n0 / n) ** 2 for n in guide],
                "-", color="tab:red", label=r"$O(h^2)$")
    axis.set_xlabel(r"$N$")
    axis.set_ylabel(label)
    axis.legend()


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--case", choices=CASES, default="shrinkage")
    parser.add_argument("--file-bases", nargs="+", required=True,
                        help="run file bases ordered coarse to fine")
    parser.add_argument("--nx", type=int, nargs="+", required=True)
    parser.add_argument("--time-steps", type=float, nargs="+", required=True)
    parser.add_argument("--profile-time", type=float, default=5.0,
                        help="time of the temperature-profile error (paper: 5 s)")
    parser.add_argument("--reference", choices=("sharp", "mushy"), default="sharp",
                        help="analytical reference: sharp-interface Stefan solution "
                             "or the finite-dT mushy Stefan similarity solution "
                             "(mushy_stefan_reference.py, matching the solver's "
                             "constitutive relations)")
    parser.add_argument("--output", default=None,
                        help="output image (default stefan_convergence_<case>.png)")
    args = parser.parse_args()

    if not len(args.file_bases) == len(args.nx) == len(args.time_steps):
        parser.error("--file-bases, --nx, and --time-steps must have equal lengths")
    if len(args.file_bases) < 2:
        parser.error("at least two runs are required")
    if any(n1 < n0 for n0, n1 in zip(args.nx, args.nx[1:])):
        parser.error("--nx must be ordered coarse to fine")

    problem = CASES[args.case]
    suffix = "" if args.reference == "sharp" else f"_{args.reference}"
    output = args.output or f"stefan_convergence_{args.case}{suffix}.png"

    runs = [
        load_run(file_base, time_step, args.profile_time)
        for file_base, time_step in zip(args.file_bases, args.time_steps)
    ]

    # Analytical reference: sharp-interface Stefan or finite-dT mushy Stefan.
    if args.reference == "mushy":
        from mushy_stefan_reference import CASES as MUSHY_CASES, solve_similarity

        mushy = solve_similarity(MUSHY_CASES[args.case])
        print(
            f"mushy reference: lambda_s={mushy.lambda_s:.8g} "
            f"lambda_l={mushy.lambda_l:.8g} lambda_m={mushy.lambda_m:.8g} "
            f"lambda_half={mushy.lambda_half:.8g} V_l={mushy.liquid_drift:.8g}"
        )
        # The numerical front is extracted as the phi = 0.5 iso-contour, so the
        # consistent reference front is lambda_half (not the T_m isotherm).
        reference_interface = mushy.interface_position
        reference_temperature = lambda x: mushy.temperature(x, args.profile_time)
    else:
        lam = solve_lambda(problem, args.profile_time)
        print(f"sharp reference: lambda={lam:.6g}")
        reference_interface = lambda t: interface_state(problem, t)["position"]
        reference_temperature = lambda x: temperature(problem, x, args.profile_time, lam)

    interface_analytical = []
    temperature_analytical = []
    for interface, profile in runs:
        interface_analytical.append(rmse([
            position - reference_interface(time)
            for time, position in sorted(interface.items())
        ]))
        temperature_analytical.append(rmse([
            value - reference_temperature(x) for x, value in profile
        ]))

    # Errors against the finest-grid numerical solution (excludes the finest run).
    finest_interface, finest_profile = runs[-1]
    finest_values = [value for _, value in finest_profile]
    interface_finest = []
    temperature_finest = []
    for interface, profile in runs[:-1]:
        common = sorted(set(interface) & set(finest_interface))
        if not common:
            raise ValueError("no common snapshot times with the finest run")
        interface_finest.append(rmse([
            interface[time] - finest_interface[time] for time in common
        ]))
        restricted = restrict_to_coarse(finest_values, len(profile))
        temperature_finest.append(rmse([
            value - reference
            for (_, value), reference in zip(profile, restricted)
        ]))
    interface_finest.append(None)
    temperature_finest.append(None)

    print(f"case={args.case} reference={args.reference} "
          f"profile_time={args.profile_time:g}")
    header = (f"{'Nx':>6} {'dt':>10} {'E_x*(ana)':>12} {'E_T(ana)':>12} "
              f"{'E_x*(fine)':>12} {'E_T(fine)':>12}")
    print(header)
    for nx, dt, exa, eta, exf, etf in zip(
        args.nx, args.time_steps, interface_analytical, temperature_analytical,
        interface_finest, temperature_finest,
    ):
        def fmt(value):
            return f"{value:12.4e}" if value is not None else f"{'-':>12}"
        print(f"{nx:>6} {dt:>10.2e} {fmt(exa)} {fmt(eta)} {fmt(exf)} {fmt(etf)}")

    print("observed orders (between successive grids):")
    for name, errors in (
        ("x* vs analytical", interface_analytical),
        ("T  vs analytical", temperature_analytical),
        ("x* vs finest", interface_finest),
        ("T  vs finest", temperature_finest),
    ):
        orders = observed_orders(args.nx, errors)
        rendered = ", ".join(
            f"{order:.2f}" if order is not None else "-" for order in orders
        )
        print(f"  {name}: {rendered}")

    figure, axes = plt.subplots(2, 2, figsize=(9.0, 8.0), constrained_layout=True)
    figure.suptitle(
        f"{args.case} Stefan problem: spatio-temporal convergence "
        f"({args.reference} reference, T at t = {args.profile_time:g} s)"
    )
    plot_panel(axes[0][0], args.nx, interface_analytical,
               r"$\mathcal{E}_{x^*}$ vs analytical [m]")
    plot_panel(axes[1][0], args.nx, temperature_analytical,
               r"$\mathcal{E}_T$ vs analytical [K]")
    plot_panel(axes[0][1], args.nx, interface_finest,
               r"$\mathcal{E}_{x^*}$ vs finest grid [m]")
    plot_panel(axes[1][1], args.nx, temperature_finest,
               r"$\mathcal{E}_T$ vs finest grid [K]")
    figure.savefig(output, dpi=200)
    print(f"wrote {output}")


if __name__ == "__main__":
    main()
