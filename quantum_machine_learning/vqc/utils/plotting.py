"""Render VQC training metrics without running training."""
import os

import matplotlib.pyplot as plt


def generate_all_plots(loss_h, acc_h, algo_dir):
    p_metrics = os.path.abspath(os.path.join(algo_dir, "VQC_Metrics.svg"))
    fig, ax1 = plt.subplots(figsize=(8, 5))
    ax1.plot(loss_h, color='#e74c3c', lw=2, label='Loss')
    ax1.set_ylabel('CrossEntropy Loss', color='#e74c3c')
    ax2 = ax1.twinx()
    ax2.plot(acc_h, color='#2ecc71', lw=2, label='Accuracy')
    ax2.set_ylabel('Test Accuracy', color='#2ecc71')
    plt.title("VQC Training Progress"); fig.tight_layout()
    fig.savefig(p_metrics); plt.close(fig);
    return p_metrics
