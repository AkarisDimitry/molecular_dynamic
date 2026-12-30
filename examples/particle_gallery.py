"""Generate a reproducible molecular dynamics and flocking gallery."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import LinearSegmentedColormap

from molecular_dynamic import LennardJones, Simulation, simulate_flock

BACKGROUND = "#202b3e"
PANEL = "#29384f"
TEXT = "#ecf0ff"
MINT = "#a9e7d3"
PEACH = "#ffc4ab"
LAVENDER = "#c7baf5"
BLUE = "#a8d6f7"
PINK = "#f8afd3"
PALETTE = LinearSegmentedColormap.from_list(
    "pastel_speed", [BLUE, MINT, LAVENDER, PINK, PEACH]
)


def build_gallery(output):
    rng = np.random.default_rng(42)
    side = 12
    box_length = 15.6
    grid = (np.indices((side, side)).reshape(2, -1).T + 0.5) * (box_length / side)
    points = grid + rng.uniform(-0.06, 0.06, grid.shape)
    velocity = rng.normal(0, 0.7, points.shape)
    velocity -= velocity.mean(axis=0)
    simulation = Simulation(
        points,
        [box_length, box_length],
        velocities=velocity,
        potential=LennardJones(),
        dt=0.002,
    )
    trajectory = simulation.run(4000, sample_every=50)
    flock = rng.uniform(0, box_length, (160, 2))
    angles = rng.uniform(0, 2 * np.pi, len(flock))
    initial_speed = 0.65 * np.column_stack((np.cos(angles), np.sin(angles))) + [
        0.75,
        0.25,
    ]
    flock_positions, flock_velocities = simulate_flock(
        flock, initial_speed, box_length, steps=800, sample_every=10, dt=0.04
    )
    speeds = np.linalg.norm(trajectory.velocities, axis=2)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.labelcolor": TEXT,
            "xtick.color": "#b8c7dc",
            "ytick.color": "#b8c7dc",
            "text.color": TEXT,
        }
    )
    figure = plt.figure(figsize=(12, 7.2), facecolor=BACKGROUND)
    grid_spec = figure.add_gridspec(
        2,
        3,
        height_ratios=[1.5, 1],
        hspace=0.44,
        wspace=0.33,
        left=0.07,
        right=0.96,
        top=0.81,
        bottom=0.15,
    )
    ax_fluid = figure.add_subplot(grid_spec[0, 0])
    ax_flock = figure.add_subplot(grid_spec[0, 1])
    ax_speed = figure.add_subplot(grid_spec[0, 2])
    ax_energy = figure.add_subplot(grid_spec[1, :2])
    ax_potential = figure.add_subplot(grid_spec[1, 2])
    for axis in [ax_fluid, ax_flock, ax_speed, ax_energy, ax_potential]:
        axis.set_facecolor(PANEL)
        for spine in axis.spines.values():
            spine.set_color("#45566e")
        axis.grid(alpha=0.10, color="#d8e3f2")
        axis.set_axisbelow(True)

    figure.text(
        0.07, 0.955, "MOLECULAR DYNAMICS", fontsize=11, weight="bold", color=MINT
    )
    figure.text(
        0.07, 0.902, "From pair forces to collective motion", fontsize=22, weight="bold"
    )
    status = figure.text(0.96, 0.925, "", fontsize=10, ha="right", color=PEACH)
    ax_fluid.set(
        title="144 Lennard-Jones particles",
        xlim=(0, box_length),
        ylim=(0, box_length),
        xlabel="x / σ",
        ylabel="y / σ",
        aspect="equal",
    )
    ax_flock.set(
        title="160 interacting agents",
        xlim=(0, box_length),
        ylim=(0, box_length),
        xlabel="x",
        ylabel="y",
        aspect="equal",
    )
    scatter = ax_fluid.scatter(
        *trajectory.positions[0].T,
        c=speeds[0],
        cmap=PALETTE,
        vmin=0,
        vmax=np.percentile(speeds, 98),
        s=25,
        edgecolor="#f6f3ff",
        linewidth=0.2,
    )
    flock_speed = np.linalg.norm(flock_velocities, axis=2)
    quiver = ax_flock.quiver(
        *flock_positions[0].T,
        *flock_velocities[0].T,
        flock_speed[0],
        cmap=PALETTE,
        clim=(0.2, 1.6),
        scale=15,
        width=0.007,
        pivot="middle",
    )
    bins = np.linspace(0, max(2.5, speeds.max()), 18)
    histogram = ax_speed.bar(
        (bins[:-1] + bins[1:]) / 2,
        np.zeros(len(bins) - 1),
        width=np.diff(bins) * 0.85,
        color=PALETTE(np.linspace(0.1, 0.95, len(bins) - 1)),
    )
    max_count = max(np.histogram(frame, bins=bins)[0].max() for frame in speeds)
    ax_speed.set(
        title="Speed distribution",
        xlabel="Speed",
        ylabel="Particle count",
        ylim=(0, 1.12 * max_count),
    )
    time = trajectory.time
    for values, label, color in [
        (trajectory.kinetic_energy, "Kinetic", PEACH),
        (trajectory.potential_energy, "Potential", BLUE),
        (trajectory.total_energy, "Total", MINT),
    ]:
        ax_energy.plot(time, values, color=color, lw=2, label=label, alpha=0.9)
    marker = ax_energy.axvline(0, color=PINK, lw=1.5, ls="--")
    ax_energy.set(
        title="Energy throughout the trajectory",
        xlabel="Simulation time",
        ylabel="Energy",
    )
    ax_energy.legend(
        loc="center right", facecolor=PANEL, edgecolor="#45566e", labelcolor=TEXT
    )
    radius = np.linspace(0.92, 2.5, 350)
    potential = LennardJones()
    pair_energy, _ = potential.radial(radius, None, None)
    shift, _ = potential.radial(np.asarray([potential.cutoff]), None, None)
    ax_potential.plot(radius, pair_energy - shift[0], color=LAVENDER, lw=2.7)
    ax_potential.fill_between(
        radius, pair_energy - shift[0], 0, color=LAVENDER, alpha=0.17
    )
    ax_potential.axhline(0, color=TEXT, lw=0.8, alpha=0.5)
    ax_potential.set(
        title="Shifted pair potential",
        xlabel="Separation / σ",
        ylabel="U / ε",
        ylim=(-1.2, 3),
    )
    figure.text(
        0.07,
        0.025,
        "Periodic boundaries  •  Velocity Verlet  •  Seeded initial state  •  Local separation, alignment & cohesion",
        color="#b8c7dc",
        fontsize=9,
    )

    def update(frame):
        scatter.set_offsets(trajectory.positions[frame])
        scatter.set_array(speeds[frame])
        quiver.set_offsets(flock_positions[frame])
        quiver.set_UVC(*flock_velocities[frame].T, flock_speed[frame])
        for bar, height in zip(histogram, np.histogram(speeds[frame], bins=bins)[0]):
            bar.set_height(height)
        marker.set_xdata([time[frame], time[frame]])
        status.set_text(f"t = {time[frame]:.2f}  /  frame {frame + 1:02d}")
        return scatter, quiver, marker, status, *histogram

    output.mkdir(parents=True, exist_ok=True)
    update(len(time) - 1)
    figure.savefig(output / "particle_dashboard.png", dpi=125, facecolor=BACKGROUND)
    animation = FuncAnimation(figure, update, frames=len(time), interval=90, blit=False)
    animation.save(output / "particle_motion.gif", writer=PillowWriter(fps=12), dpi=92)
    plt.close(figure)
    print(
        f"Energy drift: {np.ptp(trajectory.total_energy):.4g}; saved {len(time)} frames"
    )


if __name__ == "__main__":
    build_gallery(Path(__file__).resolve().parent / "results")
