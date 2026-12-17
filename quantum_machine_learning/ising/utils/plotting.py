"""Render computed Ising observables and magnetic configurations."""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

# Matplotlib needs a writable cache directory on macOS/Linux.
_MPL_CACHE = Path(tempfile.gettempdir()) / "ising-unitarylab-algorithm-mpl"
_MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_MPL_CACHE))

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.font_manager import FontProperties


def plot_observables(records: list[dict[str, object]], path: Path) -> None:
    """保存全局 Ising 观测量随时间变化的曲线。"""
    times = [float(record["time"]) for record in records]
    figure, axes = plt.subplots(2, 2, figsize=(10, 7.2))
    series = (
        ("magnetization_z", "Magnetization Z", "Mz"),
        ("magnetization_x", "Magnetization X", "Mx"),
        ("domain_wall_density", "Domain-wall density", "D"),
        ("energy_per_site", "Energy per site", "E/N"),
    )
    for axis, (field, title, ylabel) in zip(axes.flat, series):
        axis.plot(times, [float(record[field]) for record in records], "o-")
        axis.set_title(title)
        axis.set_xlabel("Time")
        axis.set_ylabel(ylabel)
        axis.grid(alpha=0.3)
    figure.tight_layout()
    figure.savefig(path)
    plt.close(figure)


def plot_magnetic_configuration(
    run: dict[str, object],
    output_path: Path,
    font: FontProperties | None,
) -> None:
    """绘制一个终态的局域 (〈Xi〉,〈Zi〉) 磁构型。"""
    local = run["local_configuration"]
    z_map = np.asarray(local["z_map"], dtype=float)
    x_map = np.asarray(local["x_map"], dtype=float)
    row_grid, col_grid = np.indices(z_map.shape)
    length = np.hypot(x_map, z_map)
    length = np.where(length > 1e-12, length, 1.0)

    figure, axis = plt.subplots(figsize=(6.5, 6.0))
    image = axis.imshow(z_map, vmin=-1.0, vmax=1.0, cmap="RdBu", origin="upper")
    axis.quiver(
        col_grid,
        row_grid,
        0.58 * x_map / length,
        -0.58 * z_map / length,
        angles="xy",
        scale_units="xy",
        scale=1.0,
        color="#142b4a",
        pivot="middle",
    )
    final = run["records"][-1]
    axis.set_title(
        f"{run['model']} 终态磁构型：p={run['trotter_order']}，χ={run['max_bond']}\n"
        f"tJ={final['time']:.3f}，Mz={final['magnetization_z']:+.4f}",
        fontproperties=font,
    )
    axis.set_xticks([])
    axis.set_yticks([])
    figure.colorbar(image, ax=axis, label=r"$\langle Z_i\rangle$")
    figure.tight_layout()
    figure.savefig(output_path)
    plt.close(figure)


def plot_magnetic_evolution_gif(
    records: list[dict[str, object]],
    output_path: Path,
) -> None:
    """把每个时间步的局域磁构型合成为 GIF。"""
    figure, axis = plt.subplots(figsize=(6.5, 6.0))

    def update(frame: int) -> None:
        axis.clear()
        record = records[frame]
        z_map = np.asarray(record["z_map"], dtype=float)
        x_map = np.asarray(record["x_map"], dtype=float)
        row_grid, col_grid = np.indices(z_map.shape)
        length = np.hypot(x_map, z_map)
        length = np.where(length > 1e-12, length, 1.0)
        axis.imshow(z_map, vmin=-1.0, vmax=1.0, cmap="RdBu", origin="upper")
        axis.quiver(
            col_grid,
            row_grid,
            0.58 * x_map / length,
            -0.58 * z_map / length,
            angles="xy",
            scale_units="xy",
            scale=1.0,
            color="#142b4a",
            pivot="middle",
        )
        axis.set_title(
            f"tJ={record['time']:.3f}, Mz={record['magnetization_z']:+.4f}, "
            f"Mx={record['magnetization_x']:+.4f}, "
            f"D={record['domain_wall_density']:.4f}"
        )
        axis.set_xticks([])
        axis.set_yticks([])

    animation = FuncAnimation(
        figure,
        update,
        frames=len(records),
        interval=500,
        repeat=True,
    )
    animation.save(output_path, writer=PillowWriter(fps=2))
    plt.close(figure)
