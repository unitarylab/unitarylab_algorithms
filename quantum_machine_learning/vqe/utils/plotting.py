"""Plot recorded VQE energy evaluations."""
import matplotlib.pyplot as plt


def plot_convergence(history, filename):
    plt.figure(figsize=(6, 4)); plt.plot(history, color='#9b59b6', lw=2)
    plt.title("Energy Convergence")
    plt.savefig(filename); plt.close()
