"""Render training metrics and display-only decision-boundary predictions."""
import os

import numpy as np
import torch
import matplotlib.pyplot as plt


def generate_metrics_plots(X_norm, y_train, model, history, acc, algo_dir):
    p_metrics = os.path.abspath(os.path.join(algo_dir, "CVQNN_Metrics.svg"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    ax1.plot(history, color='#e74c3c', lw=2); ax1.set_title("Training Loss"); ax1.set_xlabel("Epochs")
    grid_res = 15
    x_min, x_max = X_norm[:, 0].min()-0.5, X_norm[:, 0].max()+0.5
    y_min, y_max = X_norm[:, 1].min()-0.5, X_norm[:, 1].max()+0.5
    xx, yy = np.meshgrid(np.linspace(x_min, x_max, grid_res), np.linspace(y_min, y_max, grid_res))
    with torch.no_grad():
        pts = torch.tensor(np.c_[xx.ravel(), yy.ravel()], dtype=torch.float64)
        zz = model(pts).view(xx.shape).numpy()
    ax2.contourf(xx, yy, zz, levels=20, cmap="RdBu", alpha=0.8)
    ax2.scatter(X_norm[:, 0], X_norm[:, 1], c=y_train, cmap="RdBu_r", edgecolors='k')
    ax2.set_title(f"Decision Boundary (Acc: {acc:.2%})")
    plt.tight_layout(); fig.savefig(p_metrics); plt.close(fig)
    return p_metrics
