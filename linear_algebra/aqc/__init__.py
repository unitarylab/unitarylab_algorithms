"""
AQC Algorithm Module
=====================

Discrete adiabatic quantum linear system solver with coherent QSVT filtering.
Solves Ax = b through discrete AQC evolution followed by QSVT filtering.
"""

from .algorithm import AQCAlgorithm, test

__all__ = [
    'AQCAlgorithm',
    'test'
]
