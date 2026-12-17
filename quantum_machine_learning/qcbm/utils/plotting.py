"""Plot QCBM metrics and sample patterns for display."""
import os

import numpy as np
import matplotlib.pyplot as plt


def generate_all_outputs(n, target, final, history, algo_dir, grid_shape):
    """Generate and save convergence, distribution, and sampling plots."""
    paths = []
    rows, cols = grid_shape
    # 1. Loss curve
    p_loss = os.path.abspath(os.path.join(algo_dir, "QCBM_Loss.svg"))
    plt.figure(figsize=(6, 4)); plt.plot(history, color='#e67e22', lw=2)
    plt.title("QCBM KL Loss Convergence"); plt.savefig(p_loss); plt.close()
    paths.append(p_loss)

    # 2. Distribution comparison
    p_dist = os.path.abspath(os.path.join(algo_dir, "QCBM_Distribution.svg"))
    plt.figure(figsize=(10, 5)); x = np.arange(len(target))
    plt.bar(x - 0.2, target, 0.4, label='Target', alpha=0.4)
    plt.bar(x + 0.2, final, 0.4, label='QCBM Learned', color='#3498db')
    plt.legend(); plt.savefig(p_dist); plt.close()
    paths.append(p_dist)

    # 3. Sampling patterns (structured grid)
    p_samples = os.path.abspath(os.path.join(algo_dir, "QCBM_Samples.svg"))
    samples = np.random.choice(np.arange(len(final)), size=12, p=final/final.sum())
    fig = plt.figure(figsize=(15, 5))
    for i, s in enumerate(samples):
        ax = fig.add_subplot(3, 4, i+1)
        grid = np.array([int(b) for b in f"{int(s):0{n}b}"]).reshape(rows, cols)
        ax.imshow(grid, cmap='binary', vmin=0, vmax=1, interpolation='nearest')
        ax.set_xticks(np.arange(-.5, cols, 1), minor=True); ax.set_yticks(np.arange(-.5, rows, 1), minor=True)
        ax.grid(which='minor', color='gray', linestyle='-', linewidth=0.5)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(f"State: {s}")
    plt.tight_layout(); plt.savefig(p_samples); plt.close()
    paths.append(p_samples)
    return paths
