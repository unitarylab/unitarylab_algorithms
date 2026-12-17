"""Render the device structure and already computed transport observables."""
import matplotlib.pyplot as plt


def export_structure(fsyst, output_dir):
    import kwant

    fig = kwant.plot(fsyst, num_lead_cells=4, site_size=0.25,
                     hop_lw=0.08, lead_color="red", lead_site_size=0.25,
                     lead_hop_lw=0.08, colorbar=False, show=False)
    structure_path = output_dir / "kwant_square_system.png"
    fig.savefig(structure_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return structure_path


def export_ldos(fsyst, ldos, output_dir):
    """使用 Kwant 原生格点映射绘制 LDOS，返回 PNG 路径。"""
    import kwant
    fig = kwant.plotter.map(
        fsyst, ldos, cmap="Reds", oversampling=1,
        vmin=0, vmax=float(ldos.max()), show=False, fig_size=(5, 4.5),
    )
    fig.axes[0].set_title("LDOS")
    path = output_dir / "kwant_square_ldos.png"
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return path


def export_current(fsyst, bond_current, output_dir):
    """使用 Kwant 原生电流流线绘图，返回 PNG 路径。"""
    import kwant
    fig, ax = plt.subplots(figsize=(5, 4.5))
    kwant.plotter.current(
        fsyst, bond_current, relwidth=0.12,
        ax=ax, show=False, colorbar=False,
    )
    ax.set_title("Current")
    ax.set_aspect("equal")
    path = output_dir / "kwant_square_current.png"
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return path
