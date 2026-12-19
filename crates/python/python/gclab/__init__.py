"""GCLab for Python: the computational core of the GCLab app, compiled from Rust.

The gene finder returns native objects and releases the interpreter lock while it works, so a thread pool runs
several molecules at once. Every other core method (restriction, primers, folding, alignment, assembly, file
formats) is reachable through :func:`call`, the JSON door the GCLab app itself goes through.

>>> import gclab
>>> genes = gclab.find_genes(sequence, circular=True)      # doctest: +SKIP
>>> for g in genes:                                        # doctest: +SKIP
...     print(g.start, g.end, g.strand, g.score, g.translate())

:mod:`gclab.pure` holds the same gene finder written in Python and NumPy: slower, but every formula can be read
there, and its answers are the same to the bit.
"""
from __future__ import annotations

import json as _json
import re as _re
from typing import Any, Optional, Union

from . import _core
from ._core import CoreError, Gene, Genes, ReadyModel, Record, read

__version__ = _core.version()
__all__ = [
    "CoreError", "Gene", "GeneFinder", "Genes", "ReadyModel", "Record", "call", "find_genes", "read",
    "__version__",
]

MODES = ("auto", "single", "pretrained")

# Setting names whose camelCase form in the core is not the plain conversion of the Python name.
_TO_CORE = {"anti_sd": "antiSD"}
_FROM_CORE = {v: k for k, v in _TO_CORE.items()}
_DEFAULTS: Optional[dict] = None


def _core_name(name: str) -> str:
    if name in _TO_CORE:
        return _TO_CORE[name]
    head, *rest = name.split("_")
    return head + "".join(w[:1].upper() + w[1:] for w in rest)


def _python_name(name: str) -> str:
    if name in _FROM_CORE:
        return _FROM_CORE[name]
    return _re.sub(r"(?<!^)(?=[A-Z])", "_", name).lower()


def _defaults() -> dict:
    global _DEFAULTS
    if _DEFAULTS is None:
        _DEFAULTS = _json.loads(_core.GeneFinder().settings_json())
    return _DEFAULTS


def _settings_json(mode: str, code: int, settings: dict) -> str:
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, not {mode!r}")
    known = _defaults()
    out = {"mode": mode, "code": int(code)}
    for name, value in settings.items():
        key = _core_name(name)
        if key not in known or key in ("mode", "code"):
            names = ", ".join(sorted(_python_name(k) for k in known if k not in ("mode", "code")))
            raise TypeError(f"unknown gene-finder setting {name!r}; the settings are: {names}")
        out[key] = value
    return _json.dumps(out)


class GeneFinder(_core.GeneFinder):
    """Gene finder for prokaryotic DNA with fixed settings. One instance can be shared by any number of threads.

    ``mode``:
        ``"auto"`` (default) reads a molecule under 100 kb with 50 ready models trained on reference genomes and
        keeps the model under which its genes score highest; from 100 kb it trains on the molecule itself.
        ``"single"`` always trains on the molecule (it refuses one too short to train on); ``"pretrained"`` always
        uses the ready models.
    ``code``:
        NCBI genetic code (11 for bacteria and archaea, 4 for Mycoplasma).
    ``settings``:
        any other setting of the core, by its snake_case name (``min_length=90``, ``min_score=3.0``, ...);
        :attr:`settings` lists them with their values.
    """

    def __new__(cls, mode: str = "auto", code: int = 11, **settings: Any) -> "GeneFinder":
        return super().__new__(cls, _settings_json(mode, code, settings))

    def __init__(self, mode: str = "auto", code: int = 11, **settings: Any) -> None:
        pass

    @property
    def settings(self) -> dict:
        """The settings in force, by their Python names."""
        return {_python_name(k): v for k, v in _json.loads(self.settings_json()).items()}

    def __repr__(self) -> str:
        s = self.settings
        return f"GeneFinder(mode={s['mode']!r}, code={s['code']})"


def find_genes(
    molecule: Union[str, bytes, Record],
    circular: Optional[bool] = None,
    *,
    mode: str = "auto",
    code: int = 11,
    **settings: Any,
) -> Optional[Genes]:
    """Finds the genes of one molecule; see :class:`GeneFinder` for the settings.

    ``molecule`` is a :class:`Record` from :func:`read` or the bases as ``str`` or ``bytes`` (IUPAC letters, any case;
    anything else is refused so that coordinates stay positions in the given string). ``circular`` defaults to the
    record's topology, or to linear for bare bases. Returns ``None`` when the molecule is too short for any model.
    For many molecules, make one :class:`GeneFinder` and call its ``find_genes``.
    """
    return GeneFinder(mode, code, **settings).find_genes(molecule, circular)


def _encode(value: Any) -> Any:
    if isinstance(value, Record):
        return _json.loads(value.to_json())
    if isinstance(value, (bytes, bytearray)):
        return value.decode("ascii")
    raise TypeError(f"{type(value).__name__} cannot be passed to the core")


def call(method: str, *args: Any) -> Any:
    """Calls a core method by name, as the GCLab app does, and returns its answer decoded from JSON.

    The arguments are the method's arguments in order, as JSON-compatible values; a :class:`Record` is passed as
    the core's record object. Errors of the core raise :class:`CoreError`.

    >>> gclab.call("dna.reverseComplement", "ATGC")          # doctest: +SKIP
    'GCAT'
    """
    return _json.loads(_core.call_json(method, _json.dumps(list(args), default=_encode)))
