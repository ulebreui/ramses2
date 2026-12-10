#!/usr/bin/env python3
"""Check sink formation and plot the z-integrated gas density."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from ramses_io import Output, leaf_cells


def inertia_rate(positions, velocities, masses):
    position = positions - np.average(positions, axis=0, weights=masses)
    velocity = velocities - np.average(velocities, axis=0, weights=masses)
    return 2 * np.sum(masses * np.einsum("ij,ij->i", position, velocity))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("projection", type=Path, nargs="?")
    parser.add_argument("--contraction", action="store_true", help="check both inertia-rate signs")
    parser.add_argument("--expect-both", action="store_true", help="expect one sink in each clump")
    parser.add_argument("--magnetic-surface", choices=("on", "off"),
                        help="check the single-clump uniform-field case")
    args = parser.parse_args()

    snapshots = sorted(args.run_directory.glob("output_*/info.txt"))
    if not snapshots:
        parser.error("no RAMSES snapshots found")
    snapshot = snapshots[-1].parent
    output = Output(snapshot)
    velocity_fields = [f"hydro/velocity_{axis}" for axis in "xyz"]
    fields = ["hydro/density"]
    if args.contraction:
        fields.extend(velocity_fields)
    cells = leaf_cells(snapshot, fields=fields)

    resolution = 64
    if cells.ndim != 3 or cells.ncell != resolution**3 or np.any(cells.level != 6):
        parser.error("expected a complete, uniform 64^3 output")
    density = cells["hydro/density"]
    positions = cells.x.T
    centres = np.array([[0.2578125, 0.5078125, 0.5078125],
                        [0.7421875, 0.5078125, 0.5078125]])
    radius = 0.18
    names = ("Contracting clump", "Expanding clump") if args.contraction else (
        "Cold clump", "Pressure-supported clump")
    expected = [1, 1] if args.expect_both else [1, 0]
    title = ("Sink formation with virial and contraction checks" if args.contraction
             else "Sink formation in a two-clump box")
    if args.magnetic_surface:
        centres = np.array([[0.5078125, 0.5078125, 0.5078125]])
        names = ("Cold magnetized clump",)
        expected = [int(args.magnetic_surface == "on")]
        title = f"Virial surface terms {args.magnetic_surface}"

        magnetic_fields = [f"hydro/magnetic_field_{axis}" for axis in "xyz"]
        initial = leaf_cells(snapshots[0].parent, fields=magnetic_fields)
        for field, component in zip(magnetic_fields, (0.0, 0.0, 16.0)):
            if not np.allclose(initial[field], component, rtol=0, atol=1e-8):
                parser.error(f"expected a uniform initial {field} = {component}")

    for name, centre in zip(names, centres):
        inside = np.linalg.norm(positions - centre, axis=1) < radius
        if not np.any(density[inside] > 5):
            parser.error(f"the {name} clump has no gas above the collection threshold")

    active_sinks = [
        part.read_field("pos")[:, part.read_field("mass") > 0].T
        for part in output.part.get("sink", [])
    ]
    sinks = np.concatenate(active_sinks) if active_sinks else np.empty((0, 3))
    distances = np.linalg.norm(sinks[:, None, :] - centres[None, :, :], axis=2)
    counts = np.count_nonzero(distances < radius, axis=0).tolist()
    locations = "clump" if args.magnetic_surface else "left, right"
    if len(sinks) != sum(expected) or counts != expected:
        parser.error(f"expected {expected} active sinks ({locations}), got {sinks.tolist()}")

    if args.contraction:
        velocities = np.column_stack([cells[field] for field in velocity_fields])
        masses = density * cells.dx**3
        left = positions[:, 0] < cells.boxlen / 2
        rates = []
        for half in (left, ~left):
            mask = half & (density > 5)
            rates.append(inertia_rate(positions[mask], velocities[mask], masses[mask]))
        if not rates[0] < 0 < rates[1]:
            parser.error(f"expected negative left and positive right dI/dt, got {rates}")
        print(f"Gas dI/dt (code units): left {rates[0]:+.6e}, right {rates[1]:+.6e}")

    print(f"PASS {snapshot.name}: sink counts ({locations}) = {counts}; positions = {sinks.tolist()}")
    if args.projection is None:
        return

    column_density = np.zeros((resolution, resolution))
    indices = (cells.icell[:, 1], cells.icell[:, 0])
    weights = density * cells.dx
    np.add.at(column_density, indices, weights)

    if args.contraction:
        vx_proj = np.zeros_like(column_density)
        vy_proj = np.zeros_like(column_density)

        np.add.at(vx_proj, indices, weights * velocities[:, 0])
        np.add.at(vy_proj, indices, weights * velocities[:, 1])

        vx_proj = np.divide(vx_proj, column_density,
                            out=np.zeros_like(vx_proj), where=column_density > 0)
        vy_proj = np.divide(vy_proj, column_density,
                            out=np.zeros_like(vy_proj), where=column_density > 0)

    column_density *= output.info["unit_d"] * output.info["unit_l"]

    fig, ax = plt.subplots(figsize=(7.1, 5.7), layout="constrained")
    projection = ax.imshow(
        column_density, origin="lower", extent=(0, cells.boxlen, 0, cells.boxlen),
        cmap="magma", norm=LogNorm(), interpolation="nearest",
    )

    if args.contraction:
        coords = (np.arange(resolution) + 0.5) * cells.boxlen / resolution
        X, Y = np.meshgrid(coords, coords)

        stride = 4
        sl = np.s_[::stride, ::stride]

        ax.quiver(
            X[sl], Y[sl],
            vx_proj[sl], vy_proj[sl],
            color="white",
            angles="xy",
            pivot="mid",
            width=0.003,
            alpha=0.85,
            zorder=2,
        )

    if sinks.size:
        ax.scatter(sinks[:, 0], sinks[:, 1], marker="*", s=250, color="#62e6ff",
                   edgecolors="#142331", linewidths=1.1, label="Sink particle", zorder=3)
        ax.legend(loc="lower center", frameon=True)
    for (x, y, _), name, count in zip(centres, names, counts):
        label = f"{name}\n{count} {'sink' if count == 1 else 'sinks'}"
        ax.text(x, y + 0.27, label, ha="center", va="center", color="white", fontsize=9)
    ax.set(title=title, xlabel="x (code units)", ylabel="y (code units)")
    fig.colorbar(projection, ax=ax, label=r"Gas column density (g cm$^{-2}$)")
    fig.savefig(args.projection, dpi=180)
    plt.close(fig)
    print(f"Projection: {args.projection}")


if __name__ == "__main__":
    main()
