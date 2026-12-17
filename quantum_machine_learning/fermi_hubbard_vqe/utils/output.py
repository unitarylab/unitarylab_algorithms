"""Save already computed Fermi-Hubbard VQE results."""
import os

import matplotlib.pyplot as plt
import numpy as np


def generate_outputs(vqe_result, algo_dir):
    circuit_path = os.path.abspath(
        os.path.join(algo_dir, "Fermi_Hubbard_VQE_Circuit.svg")
    )
    vqe_result.circuit.draw(filename=circuit_path)

    convergence_path = os.path.abspath(
        os.path.join(algo_dir, "Fermi_Hubbard_VQE_Convergence.svg")
    )
    plt.figure(figsize=(6, 4))
    plt.plot(vqe_result.convergence, color="#3498db", lw=2)
    plt.xlabel("Evaluation")
    plt.ylabel("Energy")
    plt.title("Fermi-Hubbard VQE Energy Convergence")
    plt.tight_layout()
    plt.savefig(convergence_path)
    plt.close()

    parameters_path = os.path.abspath(
        os.path.join(algo_dir, "Fermi_Hubbard_VQE_Parameters.npy")
    )
    np.save(parameters_path, vqe_result.parameters)
    return circuit_path, [convergence_path, parameters_path]
