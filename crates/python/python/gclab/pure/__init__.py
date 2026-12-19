"""The GCLab gene finder written in Python and NumPy.

It follows the compiled core step for step, in the same floating-point order, so its genes and scores are the same to
the bit (the test suite checks this). It is many times slower than :func:`gclab.find_genes`; use it to read or
change the algorithm, not for volume.

>>> from gclab import pure
>>> p = pure.find_genes(b"ATG...", circular=False, cfg=pure.Settings(mode="auto"))   # doctest: +SKIP
>>> p.genes[0]          # (strand, start, end, length, score, coding, rbs)            # doctest: +SKIP

Needs NumPy (``pip install gclab[pure]``).
"""
from .genes import AUTO_SELF_TRAINING, Prediction, Settings, find_genes, ready_models

__all__ = ["AUTO_SELF_TRAINING", "Prediction", "Settings", "find_genes", "ready_models"]
