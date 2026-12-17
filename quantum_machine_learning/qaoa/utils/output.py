"""Export QAOA circuits, convergence curves, and MaxCut visualizations."""
import os

import matplotlib.pyplot as plt
import networkx as nx


def generate_outputs(edges, best_bits, history, qc_draw, n_qubits, algo_dir):
    paths = []
    p_circ = os.path.abspath(os.path.join(algo_dir, "QAOA_Circuit.svg"))
    qc_draw.draw(filename=p_circ);
    p_loss = os.path.abspath(os.path.join(algo_dir, "QAOA_Convergence.svg"))
    plt.figure(figsize=(6, 4)); plt.plot(history, color='#3498db', lw=2)
    plt.title("Energy Convergence"); plt.savefig(p_loss); plt.close(); paths.append(p_loss)
    p_res = os.path.abspath(os.path.join(algo_dir, "MaxCut_Solution.svg"))
    g = nx.Graph(); g.add_edges_from(edges)
    colors = ["#3498db" if best_bits[i] == "0" else "#e74c3c" for i in range(n_qubits)]
    plt.figure(figsize=(8, 6)); pos = nx.spring_layout(g)
    nx.draw(g, pos, node_color=colors, with_labels=True, node_size=800, font_color='white')
    plt.savefig(p_res); plt.close(); paths.append(p_res)
    return p_circ, paths
