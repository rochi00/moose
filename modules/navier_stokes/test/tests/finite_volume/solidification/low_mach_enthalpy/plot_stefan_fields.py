#!/usr/bin/env python3

"""Plot simulation fields against the analytical variable-density Stefan solution.

Reproduces the layout of Fig. 2 of Thirumalaisamy & Bhalla, Int. J. Multiph.
Flow 169 (2023) 104605 for one density-ratio case: (top) solid-liquid
interface position x* = s(t), (middle) temperature profiles T(x) at selected
times, and (bottom) the uniform liquid velocity u^L(t). Numerical data are the
timestep-suffixed profile snapshots written by variable_density_stefan.i; the
analytical curves come from stefan_reference.py.
"""

import argparse
import csv
import glob
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from stefan_reference import CASES, interface_state, solve_lambda, temperature


def read_snapshots(file_base, name, value_name, time_step):
    """Return [(time, [(x, value), ...]), ...] sorted by time."""
    snapshots = []
    for path in glob.glob(f"{file_base}_{name}_*.csv"):
        step = int(path.rsplit("_", 1)[-1].removesuffix(".csv"))
        with open(path, newline="", encoding="utf-8") as stream:
            profile = sorted(
                (float(row["x"]), float(row[value_name]))
                for row in csv.DictReader(stream)
            )
        snapshots.append((step * time_step, profile))
    if not snapshots:
        raise FileNotFoundError(f"no {name} CSV found for file base '{file_base}'")
    return sorted(snapshots)


def interface_crossing(profile, level=0.5):
    for (x0, value0), (x1, value1) in zip(profile, profile[1:]):
        if (value0 - level) * (value1 - level) <= 0.0 and value0 != value1:
            return x0 + (level - value0) * (x1 - x0) / (value1 - value0)
    raise ValueError(f"profile does not cross liquid fraction {level}")


def bulk_liquid_velocity(velocity_profile, interface, buffer_cells):
    """Liquid-region velocity beyond the mushy front plus a buffer."""
    spacing = velocity_profile[1][0] - velocity_profile[0][0]
    liquid = [
        value
        for x, value in velocity_profile
        if x > interface + buffer_cells * spacing
    ]
    if not liquid:
        raise ValueError("no liquid cells beyond the interface buffer")
    liquid.sort()
    return liquid[len(liquid) // 2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("--file-base", required=True)
    parser.add_argument("--time-step", type=float, required=True,
                        help="simulation time step mapping snapshot suffixes to time")
    parser.add_argument("--profile-times", type=float, nargs="+",
                        default=[1.0, 5.0, 10.0],
                        help="times for the temperature-profile panel")
    parser.add_argument("--velocity-interface-buffer-cells", type=int, default=15)
    parser.add_argument("--output", default=None,
                        help="output image (default <file-base>_fig2.png)")
    args = parser.parse_args()

    problem = CASES[args.case]
    output = args.output or f"{args.file_base}_fig2.png"

    liquid_fraction = read_snapshots(
        args.file_base, "liquid_fraction_profile", "liquid_fraction", args.time_step
    )
    temperatures = read_snapshots(
        args.file_base, "temperature_profile", "T", args.time_step
    )
    velocities = read_snapshots(
        args.file_base, "velocity_profile", "vel_x", args.time_step
    )

    times = [time for time, _ in liquid_fraction]
    interfaces = [
        interface_crossing(profile) for _, profile in liquid_fraction
    ]

    figure, (axis_s, axis_T, axis_u) = plt.subplots(
        3, 1, figsize=(5.0, 9.5), constrained_layout=True
    )
    ratio = problem.density_ratio
    figure.suptitle(
        f"{args.case} Stefan problem, "
        r"$R_\rho = \rho^\mathrm{S}/\rho^\mathrm{L} = $"
        f"{ratio:g}"
    )

    # (top) interface position x* = s(t)
    end_time = times[-1]
    dense_times = [end_time * (index + 1) / 400 for index in range(400)]
    axis_s.plot(
        dense_times,
        [interface_state(problem, time)["position"] for time in dense_times],
        "--", color="tab:orange", label="Analytical",
    )
    axis_s.plot(times, interfaces, "o", ms=4, color="tab:blue", label="Numerical")
    axis_s.set_xlabel(r"$t$ [s]")
    axis_s.set_ylabel(r"$x^* = s(t)$ [m]")
    axis_s.legend()

    # (middle) temperature profiles at selected times
    colors = plt.cm.viridis([0.15, 0.5, 0.8, 0.95])
    x_max = 3.0 * interfaces[-1]
    for color, profile_time in zip(colors, args.profile_times):
        _, profile = min(temperatures, key=lambda item: abs(item[0] - profile_time))
        points = [(x, value) for x, value in profile if x <= x_max]
        axis_T.plot(
            [x for x, _ in points], [value for _, value in points],
            "-", color=color, label=rf"$T_n$ at {profile_time:g} s",
        )
        lam = solve_lambda(problem, profile_time)
        axis_T.plot(
            [x for x, _ in points],
            [temperature(problem, x, profile_time, lam) for x, _ in points],
            "--", color=color, label=rf"$T_a$ at {profile_time:g} s",
        )
    axis_T.set_xlabel(r"$x$ [m]")
    axis_T.set_ylabel(r"$T$ [K]")
    axis_T.legend(fontsize=8)

    # (bottom) uniform liquid velocity u^L(t)
    if problem.density_ratio == 1.0:
        axis_u.text(0.5, 0.5, "No flow", transform=axis_u.transAxes,
                    ha="center", va="center")
    else:
        axis_u.plot(
            dense_times,
            [interface_state(problem, time)["liquid_velocity"]
             for time in dense_times],
            "--", color="tab:orange", label="Analytical",
        )
        axis_u.plot(
            times,
            [
                bulk_liquid_velocity(
                    profile, interface, args.velocity_interface_buffer_cells
                )
                for (_, profile), interface in zip(velocities, interfaces)
            ],
            "o", ms=4, color="tab:blue", label="Numerical",
        )
        axis_u.legend()
    axis_u.set_xlabel(r"$t$ [s]")
    axis_u.set_ylabel(r"$u^\mathrm{L}$ [m/s]")

    figure.savefig(output, dpi=200)
    print(f"wrote {output}")
    final_state = interface_state(problem, times[-1])
    print(
        f"final time {times[-1]:g}: interface numerical={interfaces[-1]:.6g} "
        f"analytical={final_state['position']:.6g} "
        f"liquid_velocity analytical={final_state['liquid_velocity']:.6g}"
    )


if __name__ == "__main__":
    main()
