"""
Quantum Machine Learning Algorithms
===================================

This module provides quantum algorithms for machine learning tasks.
"""

from .vqe import VQEAlgorithm
from .qaoa import QAOAAlgorithm
from .cvqnn import CVQNNAlgorithm
from .qcbm import QCBMAlgorithm
from .vqc import VQCAlgorithm
from .fermi_hubbard_vqe import FermiHubbardVQEAlgorithm
from .varqite import VarQITEAlgorithm
from .ising import IsingAlgorithm
from .quantum_autoencoder import QuantumAutoencoderAlgorithm
from .quantum_support_vector_machine import QuantumSupportVectorMachineAlgorithm

__all__ = [
    "VQEAlgorithm",
    "QAOAAlgorithm",
    "CVQNNAlgorithm",
    "QCBMAlgorithm",
    "VQCAlgorithm",
    "FermiHubbardVQEAlgorithm",
    "VarQITEAlgorithm",
    "IsingAlgorithm",
    "QuantumAutoencoderAlgorithm",
    "QuantumSupportVectorMachineAlgorithm",
]
