"""Run the journal-bearing parameter study and save its figures and table."""

import argparse
from pathlib import Path

import numpy as np

from bearing import analyze_journal_bearing


ASPECT_RATIOS = (0.5, 1.0, 2.0)
ECCENTRICITIES = (0.1, 0.3, 0.5, 0.7, 0.9)
PROFILE_CASE = (ASPECT_RATIOS[0], ECCENTRICITIES[-1])


def centerline(pressure):
    """Linearly interpolate to z = 0.5 when it falls between two nodes."""
    n = pressure.shape[1]
    return pressure[:, (n - 1) // 2 : n // 2 + 1].mean(axis=1)


def run_study(grid, tol):
    """Solve each case once and collect the example profile, loads and Markdown."""
    m, n = grid
    lines = [
        "# Journal bearing results",
        "",
        f"Grid of {m} x {n} nodes (theta x z), maximum update tolerance of {tol:g}.",
        "Pressure and load are dimensionless. Mirror error is max |P(theta,z) - P(theta,1-z)|.",
        "",
        "| L/D | Eccentricity ratio | Peak pressure | Load | Attitude (deg) | Mirror error |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    loads = {}
    for ratio in ASPECT_RATIOS:
        loads[ratio] = []
        for epsilon in ECCENTRICITIES:
            p, theta, load, angle = analyze_journal_bearing(epsilon, ratio, m, n, tol=tol)
            if (ratio, epsilon) == PROFILE_CASE:
                profile = centerline(p)
            loads[ratio].append(load)
            mirror_error = np.abs(p - p[:, ::-1]).max()
            lines.append(
                f"| {ratio:.1f} | {epsilon:.1f} | {p.max():.6f} | {load:.6f} "
                f"| {angle:.2f} | {mirror_error:.2e} |"
            )
    return theta, profile, loads, "\n".join(lines) + "\n"


def plot_study(theta, profile, loads, save_dir, show):
    import matplotlib

    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def chart(title, xlabel, ylabel):
        fig, ax = plt.subplots(figsize=(6.4, 4.4), layout="constrained")
        fig.get_layout_engine().set(w_pad=0.14, h_pad=0.14)
        ax.set_title(title, loc="left", pad=14, weight="bold", color="#172d46", fontsize=15)
        ax.set_xlabel(xlabel, labelpad=8, fontsize=12)
        ax.set_ylabel(ylabel, labelpad=8, fontsize=12)
        ax.grid(axis="y", color="#dce4ec", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#95a6b6")
        ax.tick_params(colors="#344b61", labelsize=11)
        return fig, ax

    fig, ax = chart("Midplane pressure", "Circumferential angle θ (rad)", "Dimensionless pressure")
    ax.fill_between(theta, profile, color="#d4f0eb")
    ratio, epsilon = PROFILE_CASE
    ax.plot(theta, profile, color="#007970", lw=2.6, label=f"L/D = {ratio},  ε = {epsilon}")
    ax.set_xticks(np.arange(5) * np.pi / 2, ["0", "π/2", "π", "3π/2", "2π"])
    ax.set_xlim(0, 2 * np.pi)
    ax.set_ylim(bottom=0)
    ax.legend(loc="upper right", edgecolor="none", framealpha=1, fontsize=11)
    fig.savefig(save_dir / "pressure_distribution.png", dpi=200)
    if not show:
        plt.close(fig)

    fig, ax = chart("Load capacity", "Eccentricity ratio ε", "Dimensionless load (log scale)")
    for (ratio, values), color, marker in zip(
        loads.items(), ("#007970", "#c45015", "#434caa"), ("o", "s", "^")
    ):
        ax.plot(
            ECCENTRICITIES, values, color=color, marker=marker, lw=2.3,
            markersize=7, label=f"L/D = {ratio:.1f}",
        )
    ax.set_xticks(ECCENTRICITIES)
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 3)))
    ax.yaxis.set_major_formatter("{x:g}")
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.legend(loc="upper left", edgecolor="none", framealpha=1, fontsize=11)
    fig.savefig(save_dir / "load_capacity.png", dpi=200)

    if show:
        plt.show()
    else:
        plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--grid", type=int, nargs=2, metavar=("M", "N"), default=(88, 22),
        help="circumferential and axial node counts (default 88 22)",
    )
    parser.add_argument(
        "--tol", type=float, default=1e-5,
        help="absolute maximum pressure update per sweep (default 1e-5)",
    )
    parser.add_argument(
        "--save-dir", type=Path, default=Path("assets"),
        help="directory for PNGs and results.md (default assets)",
    )
    parser.add_argument("--no-show", action="store_true", help="save without opening windows")
    args = parser.parse_args(argv)
    try:
        theta, profile, loads, summary = run_study(args.grid, args.tol)
    except (ValueError, RuntimeError) as exc:
        parser.error(str(exc))

    args.save_dir.mkdir(parents=True, exist_ok=True)
    (args.save_dir / "results.md").write_text(summary, encoding="utf-8")
    print(summary, end="", flush=True)
    plot_study(theta, profile, loads, args.save_dir, show=not args.no_show)


if __name__ == "__main__":
    main()
