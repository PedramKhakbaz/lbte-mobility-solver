"""MoS2 low-field transport; no calculation or file write occurs on import."""

from .config import DIELECTRICS, SolverConfig
from .solver import solve

__version__ = "0.2.0"
__author__ = "Pedram Khakbaz"
__all__ = ["DIELECTRICS", "SolverConfig", "solve"]
