"""The GCLab gene finder in Python and NumPy: the algorithm of the Rust core (core/gclab-core/src/genefinder.rs).

This is a port of the default code path of `genefinder::find`: the same ORFs, training set, tempered dicodon score,
start model, upstream composition, length prior, per-start shadow test, junction term and exact chain, with the same
default settings. Every floating-point step is taken in the same order as in Rust and every logarithm or power goes
through the C library (`math`), so the scores are the same to the bit and the genes are the same genes.
NumPy's own `log2`, `exp2` and `power` differ from the C library in the last bit for some inputs, so they are not
used on scores.

The ready models of §4.25 are ported too: `mode` "auto" (the default) reads a molecule under 100 kb with the 50
ready models, "pretrained" always does, "single" trains on the molecule. The models are the data the compiled core
embeds (`core/gclab-core/data/gene_models.json`), read from it so that the two cannot drift apart.

Settings that switch to another code path in Rust (no overlap resolution, greedy selection instead of the chain,
interpolated or multi-class Markov models, a dicodon share of 0) are not ported.
"""
from __future__ import annotations

import bisect
import json
import math
from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------------------------------------------------------
# Settings (the defaults of GeneFinderSettings)

@dataclass
class Settings:
    code: int = 11
    start_codons: tuple = ("ATG", "GTG", "TTG")
    min_length: int = 90
    anti_sd: str = "ACCTCCTTA"
    min_paired: int = 4
    spacer_best_min: int = 4
    spacer_best_max: int = 8
    spacer_tolerance: int = 4
    training_min_length: int = 600
    max_overlap: int = 30
    min_training_bases: int = 1500
    max_order: int = 2
    min_observations_per_context: int = 50
    pseudocount: float = 1.0
    leave_one_out: bool = True
    coding_weight: float = 1.0
    rbs_weight: float = 2.0
    min_score: float = 3.0
    same_strand_overlap: int = 60
    tail_overlap: int = 120
    passes: int = 2
    junction: float = 1.5
    length_prior: float = 0.6
    start_weight: float = 3.0
    upstream_weight: float = 2.0
    short_start_scaling: bool = True
    dicodon_mix: float = 0.3
    mode: str = "auto"  # "auto", "single" or "pretrained"


HIGHEST_ORDER = 6
AUTO_SELF_TRAINING = 100_000
MODELS_FILE = None  # None: the models embedded in the compiled core
LN_2 = 0.6931471805599453
UPSTREAM = np.array([1, 2] + list(range(15, 45)), dtype=np.int64)
UPSTREAM_CLAMP = 4.0
SHORT_START = 200.0
PRIOR_BIN = 30
PRIOR_BINS = 41
FRAME_BIAS_GC = 0.6
JUNCTION_EDGES = [-120, -60, -30, -3, 0, 10, 30, 60, 150, 400]
JUNCTION_BINS = len(JUNCTION_EDGES) + 1
JUNCTION_CLAMP = 3.0
JUNCTION_NULL_OVERLAP = 300.0
I64_MAX_4 = 2305843009213693951
I64_MIN_4 = -2305843009213693952
RBS_WEIGHT_DEFAULT = 2.0
START_ITERATIONS = 10
START_PRIOR_GENES = 20.0
PRIOR_CODON = [1.15, -1.70, -1.97, -1.97]
PRIOR_SITE_NONE = -2.31
PRIOR_SITE = [[0.11, -1.69, -0.96, -2.10], [2.20, 0.96, 0.76, -0.68], [3.40, 3.39, 2.22, 1.06], [3.73, 4.25, 3.24, 2.67]]
SITE_BINS = 17
# best_bin visits length classes from the longest down and distances from the best one up; the first greatest wins.
BEST_BIN_ORDER = [1 + c * 4 + d for c in (3, 2, 1, 0) for d in range(4)]

from .codes import GENETIC_CODES  # noqa: E402


def _log2(x: float) -> float:
    """The C library's log2: −inf at 0 and NaN below 0, where `math.log2` raises (Rust's `f64::log2` is the former)."""
    if x > 0.0 or x != x:
        return math.log2(x)
    return -math.inf if x == 0.0 else math.nan


def _div(a: float, b: float) -> float:
    """IEEE division: ±inf or NaN on a zero divisor, where Python raises."""
    if b != 0.0:
        return a / b
    if a != a or a == 0.0:
        return math.nan
    return math.copysign(math.inf, a) * math.copysign(1.0, b)

# ---------------------------------------------------------------------------------------------------------------
# Sequence

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
    _CODE[_b | 0x20] = _i
_COMP = bytes.maketrans(b"ACGTURYKMBVDHSWNacgturykmbvdhswn", b"TGCAAYRMKVBHDSWNtgcaayrmkvbhdswn")
_IUPAC = {ord(c): m for c, m in zip("ACGTURYSWKMBDHVN", [1, 2, 4, 8, 8, 5, 10, 6, 9, 12, 3, 14, 13, 11, 7, 15])}
_EXPAND = [(8, 0), (2, 1), (1, 2), (4, 3)]  # IUPAC bit → index in TCAG order
_TCAG = {ord("T"): 0, ord("U"): 0, ord("C"): 1, ord("A"): 2, ord("G"): 3}
_ACGT_TO_TCAG = [2, 1, 3, 0]


def _fsum_seq(values) -> float:
    """A sum taken left to right, as Rust's iterator sum does (Python's `sum` of floats is compensated since 3.12)."""
    total = 0.0
    for v in values:
        total += v
    return total


class Code:
    def __init__(self, ident: int):
        aa, starts = GENETIC_CODES.get(ident, GENETIC_CODES[1])
        self.aa, self.starts = aa, starts

    def is_stop(self, c0: int, c1: int, c2: int) -> bool:
        """The codon of three byte values is a stop; a degenerate codon only if every variant is one."""
        a, b, c = _TCAG.get(c0), _TCAG.get(c1), _TCAG.get(c2)
        if a is not None and b is not None and c is not None:
            return self.aa[a * 16 + b * 4 + c] == "*"
        result = None
        for xm, x in _EXPAND:
            if not _IUPAC.get(c0, 0) & xm:
                continue
            for ym, y in _EXPAND:
                if not _IUPAC.get(c1, 0) & ym:
                    continue
                for zm, z in _EXPAND:
                    if not _IUPAC.get(c2, 0) & zm:
                        continue
                    r = self.aa[x * 16 + y * 4 + z]
                    if result is None:
                        result = r
                    elif result != r:
                        return False
        return result == "*"

    def is_start(self, codon: str) -> bool:
        idx = [_TCAG.get(ord(ch)) for ch in codon]
        return None not in idx and self.starts[idx[0] * 16 + idx[1] * 4 + idx[2]] == "M"


class Molecule:
    def __init__(self, bases: bytes, circular: bool):
        self.bases = bases.upper()
        self.n = len(self.bases)
        self.circular = circular
        self.rbases = self.bases.translate(_COMP)[::-1]
        self.fwd = _CODE[np.frombuffer(self.bases, dtype=np.uint8)]
        self.rev = _CODE[np.frombuffer(self.rbases, dtype=np.uint8)]

    def codes(self, strand: int) -> np.ndarray:
        return self.fwd if strand > 0 else self.rev

    def at(self, codes: np.ndarray, pos: np.ndarray) -> np.ndarray:
        """Base codes at positions (any integers): wrapped on a ring, 4 outside a linear molecule."""
        n = self.n
        if self.circular:
            return codes[np.mod(pos, n)]
        out = np.full(pos.shape, 4, dtype=np.uint8)
        ok = (pos >= 0) & (pos < n)
        out[ok] = codes[pos[ok]]
        return out

    def shifted(self, strand: int, k: int) -> np.ndarray:
        """Base codes at p + k for every position p of a strand (wrapped on a ring, 4 outside a linear molecule)."""
        s = self.codes(strand)
        n = self.n
        if self.circular:
            k %= n if n else 1
            return np.concatenate([s[k:], s[:k]]) if k else s
        out = np.full(n, 4, dtype=np.uint8)
        if k >= 0:
            if k < n:
                out[:n - k] = s[k:]
        else:
            if -k < n:
                out[-k:] = s[:n + k]
        return out

    def gc(self) -> float:
        known = int(np.count_nonzero(self.fwd < 4))
        gc = int(np.count_nonzero((self.fwd == 1) | (self.fwd == 2)))
        return 0.5 if known == 0 else gc / known


# ---------------------------------------------------------------------------------------------------------------
# ORFs (orf::find with alternative starts, nested starts, the stop included and a stop required), grouped by stop

@dataclass
class Orfs:
    """ORFs as columns. `lo`/`hi` are forward coordinates (hi < lo when a ring ORF crosses the origin)."""
    lo: np.ndarray
    hi: np.ndarray
    strand: np.ndarray
    length: np.ndarray


def _codon_kinds(m: Molecule, strand: int, code: Code, starts: set) -> np.ndarray:
    """Kind of the codon at every position of a strand: 1 stop, 2 allowed start, 0 other (ring: read across the end)."""
    s = m.codes(strand)
    raw = m.bases if strand > 0 else m.rbases
    n = m.n
    if m.circular:
        idx = np.arange(n)
        a, b, c = s, s[(idx + 1) % n], s[(idx + 2) % n]
    else:
        if n < 3:
            return np.zeros(0, dtype=np.int8)
        a, b, c = s[:n - 2], s[1:n - 1], s[2:n]
    table = np.zeros(64, dtype=np.int8)
    for i in range(64):
        x, y, z = i >> 4, (i >> 2) & 3, i & 3
        codon = "ACGT"[x] + "ACGT"[y] + "ACGT"[z]
        if code.is_stop(ord(codon[0]), ord(codon[1]), ord(codon[2])):
            table[i] = 1
        elif codon in starts and code.is_start(codon):
            table[i] = 2
    pure = (a < 4) & (b < 4) & (c < 4)
    kinds = np.zeros(len(a), dtype=np.int8)
    kinds[pure] = table[(a[pure].astype(np.int64) << 4) | (b[pure].astype(np.int64) << 2) | c[pure]]
    for p in np.nonzero(~pure)[0]:
        p = int(p)
        c0, c1, c2 = raw[p], raw[(p + 1) % n], raw[(p + 2) % n]
        if code.is_stop(c0, c1, c2):
            kinds[p] = 1
    return kinds


def _strand_orfs(m: Molecule, strand: int, kinds: np.ndarray, min_length: int):
    """(start on the strand, length) of every ORF of one strand."""
    n = m.n
    starts_out, lengths_out = [], []
    if not m.circular:
        for phase in range(3):
            pos = np.arange(phase, n - 2, 3)
            k = kinds[pos]
            stops = pos[k == 1]
            st = pos[k == 2]
            nxt = np.searchsorted(stops, st, side="right")
            ok = nxt < len(stops)
            st, sp = st[ok], stops[nxt[ok]]
            length = sp + 3 - st
            keep = length >= min_length
            starts_out.append(st[keep])
            lengths_out.append(length[keep])
    else:
        chains = [(0, n // 3), (1, n // 3), (2, n // 3)] if n % 3 == 0 else [(0, n)]
        for first, count in chains:
            pos = (first + 3 * np.arange(count)) % n
            k = kinds[pos]
            stop_at = np.nonzero(k == 1)[0]
            if len(stop_at) == 0:
                continue
            rot = (stop_at[0] + np.arange(count + 1)) % count
            cyc, kc = pos[rot], k[rot]
            stops = np.nonzero(kc == 1)[0]
            stops = stops[stops >= 1]
            st = np.nonzero(kc == 2)[0]
            st = st[(st >= 1) & (st <= count)]
            nxt = np.searchsorted(stops, st, side="right")
            ok = nxt < len(stops)
            st, sk = st[ok], stops[nxt[ok]]
            span = (sk - st) * 3 + 3
            keep = (span <= n) & (span >= min_length)
            starts_out.append(cyc[st[keep]])
            lengths_out.append(span[keep])
    if not starts_out:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    return np.concatenate(starts_out).astype(np.int64), np.concatenate(lengths_out).astype(np.int64)


def find_orfs(m: Molecule, cfg: Settings) -> Orfs:
    code = Code(cfg.code)
    allowed = {c.upper().replace("U", "T") for c in cfg.start_codons}
    n = m.n
    cols = []
    for strand in (1, -1):
        kinds = _codon_kinds(m, strand, code, allowed)
        start, length = _strand_orfs(m, strand, kinds, max(cfg.min_length, 6))
        lo = start if strand > 0 else n - start - length
        if m.circular:
            lo = np.mod(lo, n)
        hi = np.where(lo + length > n, lo + length - n, lo + length)
        cols.append((lo, hi, np.full(len(lo), strand, dtype=np.int64), length))
    lo = np.concatenate([c[0] for c in cols])
    hi = np.concatenate([c[1] for c in cols])
    strand = np.concatenate([c[2] for c in cols])
    length = np.concatenate([c[3] for c in cols])
    order = np.lexsort((-strand, lo, -length))
    return Orfs(lo[order], hi[order], strand[order], length[order])


def stop_key(lo, hi, strand):
    return np.where(strand > 0, hi, -lo - 1)


@dataclass
class Groups:
    """ORFs that share a stop, in the order of their longest ORF; rows offs[g]:offs[g+1], longest first."""
    orfs: Orfs
    offs: np.ndarray
    group: np.ndarray  # group of each row

    @property
    def count(self):
        return len(self.offs) - 1


def make_groups(o: Orfs) -> Groups:
    key = stop_key(o.lo, o.hi, o.strand)
    _, first, inverse = np.unique(key, return_index=True, return_inverse=True)
    rank = np.empty(len(first), dtype=np.int64)
    rank[np.argsort(first, kind="stable")] = np.arange(len(first))
    gid = rank[inverse]
    order = np.argsort(gid, kind="stable")
    sorted_orfs = Orfs(o.lo[order], o.hi[order], o.strand[order], o.length[order])
    gid = gid[order]
    offs = np.searchsorted(gid, np.arange(len(first) + 1))
    return Groups(sorted_orfs, offs, gid)


def position(m: Molecule, lo, hi, strand):
    """First base of the ORF on its own strand."""
    return np.where(strand > 0, lo, m.n - hi)


# ---------------------------------------------------------------------------------------------------------------
# Markov model

_CELL_CACHE = {}


def markov_cells(m: Molecule, strand: int, order: int) -> np.ndarray:
    """cell = context·4 + base at every position of a strand, −1 where the base or a context base is not A/C/G/T."""
    key = (id(m), strand, order)
    hit = _CELL_CACHE.get(key)
    if hit is not None and hit[0] is m:
        return hit[1]
    s = m.codes(strand).astype(np.int64)
    cell = s.copy()
    valid = s < 4
    for back in range(1, order + 1):
        b = m.shifted(strand, -back).astype(np.int64)
        valid &= b < 4
        cell += np.where(b < 4, b, 0) << (2 * back)
    out = np.where(valid, cell, -1)
    _CELL_CACHE.clear() if len(_CELL_CACHE) > 8 else None
    _CELL_CACHE[key] = (m, out)
    return out


def orf_positions(m: Molecule, first: np.ndarray, length: np.ndarray):
    """Concatenated positions first + i, i < length, for each ORF (wrapped on a ring), and i itself."""
    total = int(length.sum())
    rows = np.repeat(np.arange(len(first)), length)
    starts = np.cumsum(length) - length
    i = np.arange(total) - np.repeat(starts, length)
    p = np.repeat(first, length) + i
    if m.circular:
        p = np.mod(p, m.n)
    return rows, i, p


@dataclass
class Model:
    order: int
    training: Orfs
    bases: int
    coding: np.ndarray
    null: np.ndarray
    table: np.ndarray  # 3 phases × contexts × 4, bits


def log_odds_table(order: int, coding: np.ndarray, null: np.ndarray, pc: float) -> np.ndarray:
    contexts = 1 << (2 * order)
    out = np.zeros(3 * contexts * 4)
    for ctx in range(contexts):
        null_sum = int(null[ctx * 4:ctx * 4 + 4].sum())
        for phase in range(3):
            row = (phase * contexts + ctx) * 4
            s = int(coding[row:row + 4].sum())
            for b in range(4):
                p_coding = (float(coding[row + b]) + pc) / (float(s) + 4.0 * pc)
                p_null = (float(null[ctx * 4 + b]) + pc) / (float(null_sum) + 4.0 * pc)
                out[row + b] = _log2(p_coding / p_null)
    return out


def build_model(m: Molecule, chosen: Orfs, cfg: Settings):
    bases = int((chosen.length - 3).sum())
    if not (bases > 0 and bases >= cfg.min_training_bases):
        return None
    order = max(0, min(cfg.max_order, HIGHEST_ORDER))
    while order > 0 and bases < cfg.min_observations_per_context * 3 * (1 << (2 * order)):
        order -= 1
    contexts = 1 << (2 * order)
    row = 4 * contexts
    coding = np.zeros(3 * row, dtype=np.int64)
    for strand in (1, -1):
        sel = chosen.strand == strand
        if not sel.any():
            continue
        cells = markov_cells(m, strand, order)
        first = position(m, chosen.lo[sel], chosen.hi[sel], chosen.strand[sel])
        _, i, p = orf_positions(m, first, chosen.length[sel] - 3)
        c = cells[p]
        ok = c >= 0
        coding += np.bincount((i[ok] % 3) * row + c[ok], minlength=3 * row)
    null = np.zeros(row, dtype=np.int64)
    for strand in (1, -1):
        c = markov_cells(m, strand, order)
        null += np.bincount(c[c >= 0], minlength=row)
    pc = cfg.pseudocount if cfg.pseudocount > 0.0 else 1.0
    return Model(order, chosen, bases, coding, null, log_odds_table(order, coding, null, pc))


def train(m: Molecule, g: Groups, cfg: Settings):
    o = g.orfs
    gc = m.gc()
    longest = g.offs[:-1]
    cand = longest[o.length[longest] >= cfg.training_min_length]

    def frame_bias_ok(r):
        first = int(position(m, o.lo[r], o.hi[r], o.strand[r]))
        L = int(o.length[r]) - 3
        if L <= 0:
            return False
        b = m.at(m.codes(int(o.strand[r])), first + np.arange(L))
        ph = np.arange(L) % 3
        known = np.bincount(ph[b < 4], minlength=3)
        gcs = np.bincount(ph[(b == 1) | (b == 2)], minlength=3)
        f = [0.0 if known[k] == 0 else gcs[k] / known[k] for k in range(3)]
        return f[2] > f[0] and f[2] > f[1]

    def pieces(r):
        lo, L = int(o.lo[r]), int(o.length[r])
        if lo + L <= m.n:
            return (lo, lo + L, 0, 0)
        return (lo, m.n, 0, lo + L - m.n)

    def pick(use_filter):
        chosen = []
        P = np.zeros((len(cand), 4), dtype=np.int64)
        k = 0
        for r in cand:
            if use_filter and not frame_bias_ok(r):
                continue
            a = pieces(r)
            if k:
                q = P[:k]
                ov = np.zeros(k, dtype=np.int64)
                for (xl, xh) in ((a[0], a[1]), (a[2], a[3])):
                    ov += np.maximum(0, np.minimum(q[:, 1], xh) - np.maximum(q[:, 0], xl))
                    ov += np.maximum(0, np.minimum(q[:, 3], xh) - np.maximum(q[:, 2], xl))
                if (ov > cfg.max_overlap).any():
                    continue
            P[k] = a
            k += 1
            chosen.append(r)
        return np.array(chosen, dtype=np.int64)

    chosen = pick(True) if gc >= FRAME_BIAS_GC else np.zeros(0, dtype=np.int64)
    if int((o.length[chosen] - 3).sum()) < max(cfg.min_training_bases, 1):
        chosen = pick(False)
    sel = Orfs(o.lo[chosen], o.hi[chosen], o.strand[chosen], o.length[chosen])
    return build_model(m, sel, cfg)


# ---------------------------------------------------------------------------------------------------------------
# Tempered dicodon score

def hexamer_array(m: Molecule, strand: int) -> np.ndarray:
    """The hexamer that begins at every position of a strand (read across the end of a ring), −1 if not A/C/G/T."""
    n = m.n
    h = np.zeros(n, dtype=np.int64)
    ok = np.ones(n, dtype=bool)
    for k in range(6):
        b = m.shifted(strand, k).astype(np.int64)
        ok &= b < 4
        h = h * 4 + np.where(b < 4, b, 0)
    return np.where(ok, h, -1)


class Dicodon:
    def __init__(self, m: Molecule, training: Orfs, mix: float, hexes):
        self.mix = min(mix, 1.0)
        background = np.zeros(4096)
        seen = 0
        for strand in (1, -1):
            h = hexes[strand][:max(m.n - 5, 0)]
            h = h[h >= 0]
            background += np.bincount(h, minlength=4096)
            seen += len(h)
        self.background = background / float(seen)
        genes = np.zeros(4096)
        for strand in (1, -1):
            sel = training.strand == strand
            first = position(m, training.lo[sel], training.hi[sel], training.strand[sel])
            codons = (training.length[sel] - 3) // 3
            _, c, p0 = orf_positions(m, first, codons)
            p = p0 + 2 * c  # first + 3c
            if m.circular:
                p = np.mod(p, m.n)
            h = hexes[strand][p] if not m.circular else hexes[strand][p]
            h = h[h >= 0]
            genes += np.bincount(h, minlength=4096)
        self.genes = genes
        self.total = float(genes.sum())
        self.one_minus = 1.0 - self.mix
        self.weight = np.array([self.term(h, 0.0, 0.0) for h in range(4096)])

    def term(self, h: int, own: float, own_total: float) -> float:
        b = self.background[h]
        if b <= 0.0:
            return 0.0
        total = self.total - own_total
        g = max(self.genes[h] - own, 0.0) / total if total > 0.0 else 0.0
        return _log2((self.one_minus * g + self.mix * b) / b)


# ---------------------------------------------------------------------------------------------------------------
# Helpers over groups

class Layout:
    """Segments laid out by size (stable), so that segments of one size form a contiguous block that reshapes to a
    matrix; a running sum along its rows is then exactly the left-to-right loop of each segment."""

    def __init__(self, sizes: np.ndarray):
        self.sizes = sizes
        order = np.argsort(sizes, kind="stable")
        ss = sizes[order]
        starts = np.zeros(len(order) + 1, dtype=np.int64)
        starts[1:] = np.cumsum(ss)
        self.total = int(starts[-1])
        self.seg_start = np.empty(len(sizes), dtype=np.int64)
        self.seg_start[order] = starts[:-1]
        bounds = np.concatenate([[0], np.nonzero(np.diff(ss))[0] + 1, [len(ss)]]).astype(np.int64)
        self.blocks = [(int(starts[a]), int(ss[a]), int(b - a), order[a:b]) for a, b in zip(bounds[:-1], bounds[1:]) if b > a and ss[a] > 0]

    def chunks(self, limit: int = 1 << 22):
        """Runs of blocks with at most `limit` elements (a larger block alone)."""
        run, size = [], 0
        for blk in self.blocks:
            n = blk[1] * blk[2]
            if run and size + n > limit:
                yield run
                run, size = [], 0
            run.append(blk)
            size += n
        if run:
            yield run

    @staticmethod
    def elements(run):
        """For a run of blocks: segment of each element, index within the segment, and the run's first offset."""
        segs = np.concatenate([np.repeat(rows, L) for (_, L, _, rows) in run])
        idx = np.concatenate([np.tile(np.arange(L), cnt) for (_, L, cnt, _) in run])
        return segs, idx, run[0][0]

    @staticmethod
    def cumsum(values: np.ndarray, run, base: int, reverse: bool) -> np.ndarray:
        """Running sums within each segment of a run (values in the run's layout): from the end when `reverse`."""
        out = np.empty_like(values)
        for (a, L, cnt, _) in run:
            lo = a - base
            blk = values[lo:lo + L * cnt].reshape(cnt, L)
            np.cumsum(blk[:, ::-1] if reverse else blk, axis=1, out=out[lo:lo + L * cnt].reshape(cnt, L))
        return out


def segmented_previous_max(values: np.ndarray, offs: np.ndarray) -> np.ndarray:
    """For each element, the greatest earlier element of its segment (−inf for the first)."""
    out = np.full(len(values), -np.inf)
    sizes = np.diff(offs)
    depth = 1
    alive = np.nonzero(sizes > 1)[0]
    while len(alive):
        idx = offs[alive] + depth
        out[idx] = np.maximum(out[idx - 1], values[idx - 1])
        depth += 1
        alive = alive[sizes[alive] > depth]
    return out


def short_scaled(x: np.ndarray, length: np.ndarray, on: bool) -> np.ndarray:
    if not on:
        return x
    n = np.maximum(length, 1).astype(np.float64)
    return np.where(n >= SHORT_START, x, np.where(x > 0.0, x * n / SHORT_START, x * SHORT_START / n))


def windows(m: Molecule, strand: np.ndarray, start: np.ndarray, width: int) -> np.ndarray:
    """The `width` bases before each start on its own strand (S × width), 4 where there is no base."""
    W = np.empty((len(start), width), dtype=np.uint8)
    for s in (1, -1):
        sel = strand == s
        if not sel.any():
            continue
        p = start[sel][:, None] - width + np.arange(width)[None, :]
        W[sel] = m.at(m.codes(s), p)
    return W


def spacing_factor(spacer: int, cfg: Settings) -> float:
    outside = 0
    if spacer < cfg.spacer_best_min:
        outside = cfg.spacer_best_min - spacer
    if spacer > cfg.spacer_best_max:
        outside = spacer - cfg.spacer_best_max
    if outside == 0:
        return 1.0
    if outside > cfg.spacer_tolerance:
        return 0.0
    return 1.0 - outside / (cfg.spacer_tolerance + 1)


def sd_motif(anti: str) -> list:
    a = [ch for ch in anti.upper().replace("U", "T") if ch in "ACGT"]
    rc = "".join({"A": "T", "C": "G", "G": "C", "T": "A"}[ch] for ch in reversed(a))
    return ["ACGT".index(ch) for ch in rc]


def binding_scores(m: Molecule, strand, pos, motif, cfg: Settings) -> np.ndarray:
    """The score of the best Shine–Dalgarno pairing in front of each start (0 where none), as `binding`."""
    mm = len(motif)
    need = max(cfg.min_paired, 1)
    nearest = max(0, cfg.spacer_best_min - cfg.spacer_tolerance)
    farthest = cfg.spacer_best_max + cfg.spacer_tolerance
    S = len(pos)
    if not (m.n > 0 and mm >= need and nearest <= farthest):
        return np.zeros(S)
    width = farthest + mm
    W = windows(m, strand, pos, width)
    found = np.zeros(S, dtype=bool)
    best_score = np.zeros(S)
    best_paired = np.zeros(S, dtype=np.int64)
    mot = np.array(motif, dtype=np.uint8)
    for spacer in range(nearest, farthest + 1):
        factor = spacing_factor(spacer, cfg)
        if factor <= 0.0:
            continue
        j0 = width - spacer - mm
        match = W[:, j0:j0 + mm] == mot[None, :]
        run = np.zeros(S, dtype=np.int64)
        longest = np.zeros(S, dtype=np.int64)
        for j in range(mm):
            run = np.where(match[:, j], run + 1, 0)
            longest = np.maximum(longest, run)
        score = longest.astype(np.float64) * factor
        upd = (longest >= need) & (~found | (score > best_score) | ((score == best_score) & (longest > best_paired)))
        found |= upd
        best_score = np.where(upd, score, best_score)
        best_paired = np.where(upd, longest, best_paired)
    return np.where(found, best_score, 0.0)


def sd_core(motif: list) -> list:
    if len(motif) <= 6:
        return list(motif)
    g = lambda w: sum(1 for b in w if b == 2)
    best = 0
    for i in range(1, len(motif) - 6 + 1):
        if g(motif[i:i + 6]) > g(motif[best:best + 6]):
            best = i
    return motif[best:best + 6]


def site_masks(m: Molecule, strand, pos, core: list) -> np.ndarray:
    """The binding-site cells in front of each start (bit mask; bit 0 — none), as `site_mask`."""
    Wd = 21
    W = windows(m, strand, pos, Wd)
    n = min(len(core), 6)
    S = len(pos)
    eq = [[(W[:, j] == core[k]) for k in range(n)] for j in range(Wd)]
    zero = np.zeros(S, dtype=np.int16)
    run = [[zero] * 8 for _ in range(Wd + 2)]
    for j in range(Wd - 1, -1, -1):
        for k in range(n - 1, -1, -1):
            run[j][k] = run[j + 1][k + 1] + eq[j][k]
    mask = np.zeros(S, dtype=np.int64)
    for length in range(3, n + 1):
        for off in range(0, n - length + 1):
            for gap in range(4, 16):
                j = Wd - gap - length
                wrong = length - (run[j][off] - run[j + length][off + length])
                distance = 1 if gap < 5 else 0 if gap <= 10 else 2 if gap <= 12 else 3
                exact = wrong == 0
                mask |= np.where(exact, 1 << (1 + (length - 3) * 4 + distance), 0)
                if length >= 5:
                    one = (wrong == 1) & eq[j][off] & eq[j + length - 1][off + length - 1]
                    mask |= np.where(one, 1 << (1 + (length - 5) * 4 + distance), 0)
    return np.where(mask == 0, 1, mask)


def best_bins(masks: np.ndarray, weights: list) -> np.ndarray:
    """best_bin for each mask."""
    out = np.zeros(len(masks), dtype=np.int64)
    none = (masks & 1) != 0
    vals = np.full((len(masks), 16), -np.inf)
    for col, b in enumerate(BEST_BIN_ORDER):
        has = ((masks >> b) & 1) == 1
        vals[has, col] = weights[b]
    arg = np.argmax(vals, axis=1)
    out = np.array(BEST_BIN_ORDER, dtype=np.int64)[arg]
    out[none] = 0
    out[np.isneginf(vals.max(axis=1)) & ~none] = 0
    return out


def feature_weights(real, all_, prior, clamp):
    def cl(x):
        return min(max(x, -clamp), clamp)
    nr, nb = _fsum_seq(real), _fsum_seq(all_)
    if nb <= 0.0:
        return [cl(w) for w in prior]
    q = [a / nb for a in all_]
    z = _fsum_seq(qk * math.exp2(w) for qk, w in zip(q, prior))
    out = []
    for k in range(len(real)):
        if q[k] <= 0.0 or z <= 0.0:
            out.append(cl(prior[k]))
            continue
        p0 = q[k] * math.exp2(prior[k]) / z
        out.append(cl(_log2(((real[k] + START_PRIOR_GENES * p0) / (nr + START_PRIOR_GENES)) / q[k])))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Prediction

@dataclass
class Prediction:
    model: Model
    genes: list      # rows: (strand, start, end, length, score, coding, rbs)
    rejected: list
    pretrained: dict | None = None  # the ready model chosen: name, accession, gc, value, tried


def junction_null(free: float) -> list:
    def tail(x):
        return 1.0 if x <= 0 else math.exp(-float(x) / free)
    z = 1.0 + JUNCTION_NULL_OVERLAP / free
    out = []
    for b in range(JUNCTION_BINS):
        hi = JUNCTION_EDGES[b] if b < len(JUNCTION_EDGES) else I64_MAX_4
        lo = I64_MIN_4 if b == 0 else JUNCTION_EDGES[b - 1]
        gap = tail(max(lo, 0)) - tail(hi) if hi > 0 else 0.0
        overlap = max(float(min(hi, 0)) - max(float(lo), -JUNCTION_NULL_OVERLAP), 0.0) / free if lo < 0 else 0.0
        out.append(max((gap + overlap) / z, 1e-4))
    return out


def junction_bin(gap: int) -> int:
    b = 0
    while b < len(JUNCTION_EDGES) and gap > JUNCTION_EDGES[b]:
        b += 1
    return b


def junction_table(m: Molecule, prev: list, weight: float) -> list:
    genes = [g for g in prev if g[1] + g[3] <= m.n]  # (strand, lo, hi, length)
    genes.sort(key=lambda g: g[1])
    observed = [0.0] * (3 * JUNCTION_BINS)
    pairs = 0.0
    coding = 0
    for g in genes:
        coding += g[3]
    for a, b in zip(genes, genes[1:]):
        gap = b[1] - (a[1] + a[3])
        arr = 0 if a[0] == b[0] else (1 if a[0] < 0 else 2)
        observed[arr * JUNCTION_BINS + junction_bin(gap)] += 1.0
        pairs += 1.0
    if pairs < 20.0:
        return [0.0] * (3 * JUNCTION_BINS)
    free = float(max(m.n - coding, 1)) / float(max(len(genes), 1))
    null_gap = junction_null(free)
    null_arr = [0.5, 0.25, 0.25]
    out = []
    for i in range(3 * JUNCTION_BINS):
        a, b = divmod(i, JUNCTION_BINS)
        p = (observed[i] + 0.5) / (pairs + 0.5 * 3.0 * JUNCTION_BINS)
        q = max(null_arr[a] * null_gap[b], 1e-9)
        out.append(weight * min(max(_log2(p / q), -JUNCTION_CLAMP), JUNCTION_CLAMP))
    return out


def predict(m: Molecule, g: Groups, model: Model, cfg: Settings, prev: list, hexes, fixed: dict | None = None,
            shared: dict | None = None) -> Prediction:
    shared = {} if shared is None else shared
    o = g.orfs
    n = m.n
    G = g.count
    offs = g.offs
    sizes = np.diff(offs)
    longest_row = offs[:-1]
    rows_group = g.group
    motif = sd_motif(cfg.anti_sd)
    tr = model.training
    tr_key = stop_key(tr.lo, tr.hi, tr.strand)
    key_to_tr = {int(k): i for i, k in enumerate(tr_key)}
    gkey = stop_key(o.lo[longest_row], o.hi[longest_row], o.strand[longest_row])
    in_training = np.array([int(k) in key_to_tr for k in gkey], dtype=bool)
    dic = FixedDicodon(fixed["dicodon"]) if fixed is not None else Dicodon(m, tr, cfg.dicodon_mix, hexes)

    # --- coding score: the dicodon sums from each group's stop back to every start
    gstrand = o.strand[longest_row]
    gfirst = position(m, o.lo[longest_row], o.hi[longest_row], gstrand)
    codons = (o.length[longest_row] - 3) // 3
    lay = Layout(codons)
    tr_at = np.full(G, -1, dtype=np.int64)  # first codon of the frame's own training gene, if any
    if cfg.leave_one_out:
        for gi in np.nonzero(in_training)[0]:
            ti = key_to_tr[int(gkey[gi])]
            tr_at[gi] = (int(o.length[longest_row[gi]]) - int(tr.length[ti])) // 3
    suf = np.empty(lay.total)
    hext = {}
    for s_ in (1, -1):
        hx = hexes[s_]
        if m.circular:
            P = int(min(3 * int(codons.max()) + 6, n)) if G else 0
            hext[s_] = (np.concatenate([hx, hx[:P]]), 0, True)
        else:
            hext[s_] = (hx, 0, False)
    if "steps" not in shared:
        steps = []
        for run in lay.chunks():
            segs, c, base = Layout.elements(run)
            p = gfirst[segs] + 3 * c
            st = gstrand[segs]
            h = np.empty(len(p), dtype=np.int64)
            for s_ in (1, -1):
                sel = st == s_
                arr, _, circ = hext[s_]
                ps = p[sel]
                if circ:
                    ps = np.mod(ps, n) if int(ps.max(initial=0)) >= len(arr) else ps
                    h[sel] = arr[ps]
                else:
                    ok = ps < n
                    hh = np.full(len(ps), -1, dtype=np.int64)
                    hh[ok] = arr[ps[ok]]
                    h[sel] = hh
            steps.append((run, segs, c, base, h))
        shared["steps"] = steps
    for run, segs, c, base, h in shared["steps"]:
        w = np.where(h >= 0, dic.weight[np.maximum(h, 0)], 0.0)
        own_at = tr_at[segs]
        loo = own_at >= 0
        if loo.any():
            # The frame's own training gene is the run of steps from its first codon to the stop.
            seg_l, c_l, h_l = segs[loo], c[loo], h[loo]
            mine = (c_l >= own_at[loo]) & (h_l >= 0)
            own_total = np.bincount(seg_l[mine], minlength=G).astype(np.float64)
            keys = seg_l[mine] * 4096 + h_l[mine]
            uk, uc = np.unique(keys, return_counts=True)
            q = seg_l * 4096 + np.maximum(h_l, 0)
            pos_k = np.searchsorted(uk, q)
            pos_k = np.minimum(pos_k, max(len(uk) - 1, 0))
            own = np.where((len(uk) > 0) & (uk[pos_k] == q), uc[pos_k], 0).astype(np.float64) if len(uk) else np.zeros(len(q))
            ot = own_total[seg_l]
            bvals = dic.background[np.maximum(h_l, 0)]
            total = dic.total - ot
            gv = np.where(total > 0.0, np.maximum(dic.genes[np.maximum(h_l, 0)] - own, 0.0) / np.where(total > 0.0, total, 1.0), 0.0)
            x = (dic.one_minus * gv + dic.mix * bvals) / np.where(bvals > 0.0, bvals, 1.0)
            ux, inv = np.unique(x, return_inverse=True)
            lx = np.array([_log2(v) if v > 0.0 else 0.0 for v in ux.tolist()])[inv]
            term = np.where((h_l >= 0) & (bvals > 0.0), lx, 0.0)
            use = ot > 0.0
            wl = w[loo]
            wl[use] = term[use]
            w[loo] = wl
        suf[base:base + len(w)] = Layout.cumsum(w, run, base, reverse=True)
    at = (o.length[longest_row][rows_group] - o.length) // 3
    K = codons[rows_group]
    coding = np.where(at < K, suf[np.clip(lay.seg_start[rows_group] + (K - 1 - at), 0, max(lay.total - 1, 0))], 0.0)

    # --- binding sites
    if "rbs" not in shared:
        shared["spos"] = position(m, o.lo, o.hi, o.strand)
        shared["rbs"] = binding_scores(m, o.strand, shared["spos"], motif, cfg)
    spos, rbs = shared["spos"], shared["rbs"]
    score = cfg.coding_weight * coding + cfg.rbs_weight * rbs

    # --- start model
    if cfg.start_weight > 0.0:
        given = (fixed["startCodon"], fixed["site"]) if fixed is not None else None
        score = start_model(m, g, coding, spos, motif, in_training, cfg, given, shared)

    # --- upstream composition
    if fixed is not None:
        if cfg.upstream_weight > 0.0 and len(fixed["upstream"]) == 4 * len(UPSTREAM):
            score = score + short_scaled(upstream_fixed_scores(m, o, spos, fixed, cfg, shared), o.length, cfg.short_start_scaling)
    elif prev and cfg.upstream_weight > 0.0:
        score = score + short_scaled(upstream_scores(m, o, spos, prev, cfg), o.length, cfg.short_start_scaling)

    # --- length prior
    if fixed is not None:
        if cfg.length_prior > 0.0 and len(fixed["lengthPrior"]) == PRIOR_BINS:
            glen = o.length[longest_row]
            bins = np.minimum(np.maximum(glen, 0) // PRIOR_BIN, PRIOR_BINS - 1)
            prior = np.array([cfg.length_prior * x for x in fixed["lengthPrior"]])
            score = score + prior[bins[rows_group]]
    elif cfg.length_prior > 0.0 and prev:
        candidates = [0.0] * PRIOR_BINS
        accepted = [0.0] * PRIOR_BINS
        glen = o.length[longest_row]
        bins = np.minimum(np.maximum(glen, 0) // PRIOR_BIN, PRIOR_BINS - 1)
        for b in bins:
            candidates[int(b)] += 1.0
        longest_by_key = {int(k): int(L) for k, L in zip(gkey, glen)}
        for (s_, lo_, hi_, L_) in prev:
            k = hi_ if s_ > 0 else -lo_ - 1
            L = longest_by_key.get(k, L_)
            accepted[min(max(L, 0) // PRIOR_BIN, PRIOR_BINS - 1)] += 1.0
        prior = []
        for b in range(PRIOR_BINS):
            pp = min(max((accepted[b] + 0.5) / (candidates[b] + 1.0), 1e-9), 0.999)
            prior.append(cfg.length_prior * _log2(pp / (1.0 - pp)))
        prior = np.array(prior)
        score = score + prior[bins[rows_group]]

    # --- best start of each group, then groups by score
    order_in = np.lexsort((-o.length, -score, rows_group))
    best_row = order_in[offs[:-1]]
    gorder = np.lexsort((-o.strand[best_row], o.lo[best_row], -o.length[best_row], -score[best_row]))
    # rows of each group in its sorted order, groups in score order
    ranked_groups = gorder
    row_lists = order_in  # contiguous by group (group ids ascending), best first

    # --- shadow test per start
    corder = min(max(model.order, 0), HIGHEST_ORDER)
    if shared.get("cells_order") != corder:
        shared["cells"] = {s: markov_cells(m, s, corder) for s in (1, -1)}
        shared["cells_order"] = corder
    cells = shared["cells"]
    shadow = shadow_starts(m, o, g, cells, model)

    # --- chain
    if fixed is not None:
        junction = [cfg.junction * x for x in fixed["junction"]] if cfg.junction > 0.0 and len(fixed["junction"]) == 3 * JUNCTION_BINS else []
    else:
        junction = junction_table(m, prev, cfg.junction) if cfg.junction > 0.0 and prev else []
    taken, rest = chained(m, o, offs, row_lists, ranked_groups, score, shadow, cfg, junction)

    def row_dict(r):
        return (int(o.strand[r]), int(o.lo[r]), int(o.hi[r]), int(o.length[r]), float(score[r]), float(coding[r]), float(rbs[r]))

    genes = [row_dict(r) for (_, r) in taken]
    taken_groups = {gi for (gi, _) in taken}
    rejected = [row_dict(best_row[gi]) for gi in ranked_groups if gi not in taken_groups]
    key = lambda d: (-d[4], -d[3], d[1], -d[0])
    genes.sort(key=key)
    rejected.sort(key=key)
    return Prediction(model, genes, rejected)


def start_model(m: Molecule, g: Groups, coding, spos, motif, in_training, cfg: Settings, fixed=None, shared=None):
    shared = {} if shared is None else shared
    o = g.orfs
    offs = g.offs
    gc = m.gc()
    code = Code(cfg.code)
    pb = lambda b: gc / 2.0 if b in "GC" else (1.0 - gc) / 2.0
    stop = 0.0
    for a in "ACGT":
        for b in "ACGT":
            for c in "ACGT":
                if code.is_stop(ord(a), ord(b), ord(c)):
                    stop += pb(a) * pb(b) * pb(c)
    no_stop = min(max(1.0 - stop, 0.5), 1.0 - 1e-9)

    def chance(codons):
        q = no_stop ** codons
        return _log2(_div(1.0 - q, q))

    base, long_ = chance(80.0), chance(1000.0)
    lengths = o.length
    uniq = np.unique(lengths)
    lmap = {}
    for L in uniq:
        cd = float(L) / 3.0
        lmap[int(L)] = (long_ - base) * (cd - 80.0) / 920.0 if cd > 1000.0 else chance(cd) - base
    l_raw = np.array([lmap[int(L)] for L in lengths])
    c_raw = cfg.coding_weight * coding
    prev_c = segmented_previous_max(c_raw, offs)
    prev_l = segmented_previous_max(l_raw, offs)
    c = np.where(c_raw > prev_c, c_raw, c_raw - (prev_c - c_raw))
    l = np.where(l_raw > prev_l, l_raw, l_raw - np.maximum(np.minimum(prev_l - l_raw, l_raw), 0.0))
    c = np.where((l > 3.0 / LN_2) & (c < 0.5 * l), 0.5 * l, c)
    adjusted = c + l

    if "cbin" not in shared:
        core = sd_core(motif)
        shared["masks"] = site_masks(m, o.strand, spos, core)
        cbin = np.full(len(lengths), 3, dtype=np.int64)
        sc = start_codons(m, o, spos)
        cbin[sc == 0] = 0
        cbin[sc == 1] = 1
        cbin[sc == 2] = 2
        shared["cbin"] = cbin
    masks, cbin = shared["masks"], shared["cbin"]
    prior_site = [PRIOR_SITE_NONE] * SITE_BINS
    for cls, row in enumerate(PRIOR_SITE):
        for d, wv in enumerate(row):
            prior_site[1 + cls * 4 + d] = wv
    site_share = cfg.rbs_weight / RBS_WEIGHT_DEFAULT if cfg.rbs_weight > 0.0 else 0.0
    clamp = 4.0 / LN_2
    umask, inv = np.unique(masks, return_inverse=True)
    mask_counts = np.bincount(inv).astype(np.float64)
    all_c = np.bincount(cbin, minlength=4).astype(np.float64).tolist()
    tg = np.nonzero(in_training)[0]
    tg = tg[np.diff(offs)[tg] > 0]
    trow = np.concatenate([np.arange(offs[x], offs[x + 1]) for x in tg]) if len(tg) else np.zeros(0, dtype=np.int64)
    tsizes = np.diff(offs)[tg]
    toffs = np.concatenate([[0], np.cumsum(tsizes)])
    codon_w = [0.0] * 4
    site_w = [0.0] * SITE_BINS
    if fixed is not None:
        codon_w, site_w = list(fixed[0]), list(fixed[1])
    for _ in range(0 if fixed is not None else START_ITERATIONS):
        bb_u = best_bins(umask, site_w)
        bb = bb_u[inv[trow]]
        cw = np.array(codon_w)[cbin[trow]]
        sw = np.array(site_w)[bb]
        sc_t = adjusted[trow] + cfg.start_weight * (cw + site_share * sw)
        gmax = np.maximum.reduceat(sc_t, toffs[:-1]) if len(trow) else np.zeros(0)
        is_max = sc_t == np.repeat(gmax, tsizes)
        # first row reaching the maximum in each group
        idx = np.nonzero(is_max)[0]
        grp = np.searchsorted(toffs, idx, side="right") - 1
        first_idx = idx[np.unique(grp, return_index=True)[1]]
        real_c = np.bincount(cbin[trow[first_idx]], minlength=4).astype(np.float64).tolist()
        real_s = np.bincount(bb[first_idx], minlength=SITE_BINS).astype(np.float64).tolist()
        all_s = np.bincount(bb_u, weights=mask_counts, minlength=SITE_BINS).tolist()
        codon_w = feature_weights(real_c, all_c, PRIOR_CODON, clamp)
        site_w = feature_weights(real_s, all_s, prior_site, clamp)
    on = cfg.short_start_scaling
    bb = best_bins(umask, site_w)[inv]
    a = short_scaled(cfg.start_weight * np.array(codon_w)[cbin], lengths, on)
    b = short_scaled(cfg.start_weight * site_share * np.array(site_w)[bb], lengths, on)
    return adjusted + a + b


def start_codons(m: Molecule, o: Orfs, spos) -> np.ndarray:
    """0 ATG, 1 GTG, 2 TTG, 3 other."""
    out = np.full(len(spos), 3, dtype=np.int64)
    for s in (1, -1):
        sel = o.strand == s
        cs = m.codes(s)
        b0 = m.at(cs, spos[sel]).astype(np.int64)
        b1 = m.at(cs, spos[sel] + 1).astype(np.int64)
        b2 = m.at(cs, spos[sel] + 2).astype(np.int64)
        v = np.full(int(sel.sum()), 3, dtype=np.int64)
        tg = (b1 == 3) & (b2 == 2)
        v[tg & (b0 == 0)] = 0
        v[tg & (b0 == 2)] = 1
        v[tg & (b0 == 3)] = 2
        out[sel] = v
    return out


def upstream_scores(m: Molecule, o: Orfs, spos, prev: list, cfg: Settings) -> np.ndarray:
    U = len(UPSTREAM)
    counts = np.zeros((U, 4))
    for (s_, lo_, hi_, L_) in prev:
        first = lo_ if s_ > 0 else m.n - hi_
        b = m.at(m.codes(s_), first - UPSTREAM)
        for jj in range(U):
            if b[jj] < 4:
                counts[jj, b[jj]] += 1.0
    totals = [_fsum_seq(counts[jj]) for jj in range(U)]
    gc = min(max(m.gc(), 0.01), 0.99)
    bg = [(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0]
    T = np.zeros((2, U, 5))
    for mine in (0, 1):
        for jj in range(U):
            for b in range(4):
                pp = (counts[jj, b] - mine + 1.0) / (totals[jj] - mine + 4.0)
                T[mine, jj, b] = min(max(_log2(pp / bg[b]), -UPSTREAM_CLAMP), UPSTREAM_CLAMP)
    own = {(s_, lo_, L_) for (s_, lo_, hi_, L_) in prev}
    mine = np.array([(int(s), int(lo), int(L)) in own for s, lo, L in zip(o.strand, o.lo, o.length)], dtype=np.int64)
    total = np.zeros(len(spos))
    B = np.empty((len(spos), U), dtype=np.int64)
    for s in (1, -1):
        sel = o.strand == s
        B[sel] = m.at(m.codes(s), spos[sel][:, None] - UPSTREAM[None, :])
    for jj in range(U):
        total += T[mine, jj, B[:, jj]]
    return cfg.upstream_weight * total


def upstream_fixed_scores(m: Molecule, o: Orfs, spos, fixed: dict, cfg: Settings, shared: dict) -> np.ndarray:
    """The upstream score of a ready model: its counts against the composition of its own genome; no start has
    counts of its own (Upstream::fixed)."""
    U = len(UPSTREAM)
    flat = fixed["upstream"]
    counts = [flat[4 * jj:4 * jj + 4] for jj in range(U)]
    totals = [_fsum_seq(c) for c in counts]
    gc = min(max(fixed["gc"], 0.01), 0.99)
    bg = [(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0]
    T = np.zeros((U, 5))
    for jj in range(U):
        for b in range(4):
            pp = (counts[jj][b] - 0.0 + 1.0) / (totals[jj] - 0.0 + 4.0)
            T[jj, b] = min(max(_log2(pp / bg[b]), -UPSTREAM_CLAMP), UPSTREAM_CLAMP)
    if "upstream_bases" not in shared:
        B = np.empty((len(spos), U), dtype=np.int64)
        for s in (1, -1):
            sel = o.strand == s
            B[sel] = m.at(m.codes(s), spos[sel][:, None] - UPSTREAM[None, :])
        shared["upstream_bases"] = B
    B = shared["upstream_bases"]
    total = np.zeros(len(spos))
    for jj in range(U):
        total += T[jj, B[:, jj]]
    return cfg.upstream_weight * total


class FixedDicodon:
    """The dicodon score of a ready model: the weights are given, and no frame has counts of its own."""
    def __init__(self, weight):
        self.weight = np.asarray(weight, dtype=np.float64)


_MODELS = None


def ready_models(path: str | None = MODELS_FILE) -> list:
    """The 50 ready models (§4.25), `{"models": [...]}` sorted by G+C; read once. Without a path, the models the
    compiled core embeds."""
    global _MODELS
    if path is not None:
        with open(path) as f:
            return json.load(f)["models"]
    if _MODELS is None:
        from .. import _core
        _MODELS = json.loads(_core.ready_models_json())["models"]
    return _MODELS


def gc_window(gc: float):
    """Prodigal's G+C window for its anonymous mode: the ready models tried on a molecule of G+C share `gc`."""
    return min(0.88495 * gc - 0.0102337, 0.65), max(0.86596 * gc + 0.1131991, 0.35)


def chain_value(m: Molecule, genes: list, cfg: Settings, model: dict) -> float:
    """How much each gene beats `min_score`, summed left to right, plus the junction term of each pair of
    neighbours along the molecule (a gene that crosses the origin has no neighbour term)."""
    total = _fsum_seq([r[4] - cfg.min_score for r in genes])
    jt = model["junction"]
    if cfg.junction > 0.0 and len(jt) == 3 * JUNCTION_BINS:
        inside = sorted((r for r in genes if r[1] + r[3] <= m.n), key=lambda r: (r[1] + r[3], r[1]))
        for a, b in zip(inside, inside[1:]):
            gap = b[1] - (a[1] + a[3])
            arr = 0 if a[0] == b[0] else (1 if a[0] < 0 else 2)
            total += cfg.junction * jt[arr * JUNCTION_BINS + junction_bin(gap)]
    return total


def find_pretrained(m: Molecule, groups: Groups, cfg: Settings, hexes, models: list):
    """Reads the molecule with every ready model inside the G+C window and keeps the answer with the greatest chain
    value (`genefinder::find_pretrained`). None if no model qualifies."""
    low, high = gc_window(m.gc())
    shared = {}
    empty = Orfs(np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64))
    best = None
    tried = 0
    for gm in models:
        if gm["gc"] < low or gm["gc"] > high:
            continue
        order = gm["order"]
        per = 3 * (1 << (2 * min(max(order, 0), HIGHEST_ORDER))) * 4
        if len(gm["markov"]) != per or len(gm["dicodon"]) != 4096:
            continue
        model = Model(order, empty, 0, np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.asarray(gm["markov"], dtype=np.float64))
        pred = predict(m, groups, model, cfg, [], hexes, fixed=gm, shared=shared)
        tried += 1
        value = chain_value(m, pred.genes, cfg, gm)
        if best is None or value > best.pretrained["value"]:
            pred.pretrained = dict(name=gm["name"], accession=gm["accession"], gc=gm["gc"], value=value, tried=0)
            best = pred
    if best is not None:
        best.pretrained["tried"] = tried
    return best


PHASES = np.array([[0, 2, 1], [1, 0, 2], [2, 1, 0]])


def shadow_starts(m: Molecule, o: Orfs, g: Groups, cells, model: Model) -> np.ndarray:
    """Per row: the start is a shadow (another frame of its stretch scores higher than its own), as `shadow_starts`.
    Each group's stretch is read once: its own strand from the stop backwards, the other strand forwards. Groups of
    one strand and one stretch length are summed together as the rows of a matrix."""
    n = m.n
    offs = g.offs
    order = min(max(model.order, 0), HIGHEST_ORDER)
    row = (1 << (2 * order)) * 4
    t3 = np.stack([model.table[0:row], model.table[row:2 * row], model.table[2 * row:3 * row]], axis=1)
    t3f = np.vstack([t3, np.zeros((1, 3))]).ravel()  # cell·3 + phase; the extra row (cell = row) is "no base"
    lr = offs[:-1]
    glen = np.maximum(o.length[lr] - 3, 0)
    gstrand = o.strand[lr]
    gfirst = position(m, o.lo[lr], o.hi[lr], gstrand)
    other = n - gfirst - glen
    P = int(glen.max(initial=0))
    ext3 = {}
    for s_ in (1, -1):
        c = np.where(cells[s_] < 0, row, cells[s_]).astype(np.int32) * 3
        if m.circular:
            reps = -(-P // n) if n else 0
            big = np.concatenate([c] * (2 * reps + 1)) if reps else c
            ext3[s_] = big[reps * n - P: reps * n + n + P] if reps else c
        else:
            pad = np.full(P, row * 3, dtype=np.int32)
            ext3[s_] = np.concatenate([pad, c, pad])
    G = len(lr)
    lens = np.maximum(o.length - 3, 0)
    verdict_parts = np.zeros(len(o.lo), dtype=bool)
    ar = np.arange(P + 1)
    ph_shift = [((ar % 3) + sh) % 3 for sh in (0, 2, 1)]
    # for each row: its group's block and place in the block
    for s_ in (1, -1):
        gsel = np.nonzero((gstrand == s_) & (glen > 0))[0]
        if not len(gsel):
            continue
        sizes = glen[gsel]
        srt = np.argsort(sizes, kind="stable")
        gs = gsel[srt]
        ss = sizes[srt]
        bounds = np.concatenate([[0], np.nonzero(np.diff(ss))[0] + 1, [len(ss)]])
        for a0, b0 in zip(bounds[:-1], bounds[1:]):
            grp = gs[a0:b0]
            L = int(ss[a0])
            sums = []
            for side in (0, 1):
                base = (gfirst[grp] if side == 0 else other[grp]) + P
                arr = ext3[s_] if side == 0 else ext3[-s_]
                c3 = arr[base[:, None] + ar[None, :L]]
                fr = []
                for f in range(3):
                    v = t3f[c3 + ph_shift[f][None, :L]]
                    fr.append(np.cumsum(v[:, ::-1] if side == 0 else v, axis=1))
                sums.append(fr)
            # rows of these groups
            rows = np.concatenate([np.arange(offs[x], offs[x + 1]) for x in grp])
            rpos = np.repeat(np.arange(len(grp)), offs[grp + 1] - offs[grp])
            k = lens[rows] - 1
            okk = k >= 0
            kk = np.maximum(k, 0)
            own0 = sums[0][0][rpos, kk]
            res = (sums[0][1][rpos, kk] > own0) | (sums[0][2][rpos, kk] > own0)
            for f in range(3):
                res |= sums[1][f][rpos, kk] > own0
            verdict_parts[rows] = res & okk
    return verdict_parts


def allowed_overlap(sa, la, Lra, sb, lb, Lrb, cfg: Settings) -> int:
    if sa == sb:
        rule = max(cfg.same_strand_overlap, cfg.max_overlap)
    else:
        if sa > 0:
            plus_start, minus_start = la, lb
        else:
            plus_start, minus_start = lb, la
        rule = max(cfg.tail_overlap, cfg.max_overlap) if plus_start < minus_start else cfg.max_overlap
    return min(rule, min(Lra, Lrb) - 1)


def ring_overlap(n, a_lo, a_len, b_lo, b_len) -> int:
    pa = [(a_lo, a_lo + a_len)] if a_lo + a_len <= n else [(a_lo, n), (0, a_lo + a_len - n)]
    pb = [(b_lo, b_lo + b_len)] if b_lo + b_len <= n else [(b_lo, n), (0, b_lo + b_len - n)]
    t = 0
    for x in pa:
        for y in pb:
            t += max(0, min(x[1], y[1]) - max(x[0], y[0]))
    return t


def chained(m, o, offs, row_lists, ranked_groups, score, shadow, cfg: Settings, junction):
    n = m.n
    ms = cfg.min_score
    # nodes in the order of the groups by score, best start first
    node_rows = []
    node_group = []
    for gi in ranked_groups:
        a, b = int(offs[gi]), int(offs[gi + 1])
        for r in row_lists[a:b]:
            r = int(r)
            if shadow[r] or not (score[r] > ms):
                continue
            if o.lo[r] + o.length[r] > n:
                continue
            node_rows.append(r)
            node_group.append(int(gi))
    node_rows = np.array(node_rows, dtype=np.int64)
    node_group = np.array(node_group, dtype=np.int64)
    lo = o.lo[node_rows]
    hi = lo + o.length[node_rows]
    srt = np.lexsort((lo, hi))
    node_rows, node_group, lo, hi = node_rows[srt], node_group[srt], lo[srt], hi[srt]
    st = o.strand[node_rows]
    ln = o.length[node_rows]
    wt = score[node_rows] - ms
    N = len(node_rows)
    LO, HI, ST, LN, GR, WT = lo.tolist(), hi.tolist(), st.tolist(), ln.tolist(), node_group.tolist(), wt.tolist()
    reach = max(cfg.same_strand_overlap, cfg.tail_overlap, cfg.max_overlap, 0)
    jn = junction
    far_bits = jn[JUNCTION_BINS - 1] if jn else 0.0
    near = max(reach, JUNCTION_EDGES[-1]) if jn else reach
    same = max(cfg.same_strand_overlap, cfg.max_overlap)
    tail = max(cfg.tail_overlap, cfg.max_overlap)
    mo = cfg.max_overlap
    edges = JUNCTION_EDGES

    def allowed(a, b):
        if ST[a] == ST[b]:
            rule = same
        else:
            if ST[a] > 0:
                rule = tail if LO[a] < LO[b] else mo
            else:
                rule = tail if LO[b] < LO[a] else mo
        x = LN[a] if LN[a] < LN[b] else LN[b]
        return rule if rule < x - 1 else x - 1

    def overlap(a, b):
        v = (HI[a] if HI[a] < HI[b] else HI[b]) - (LO[a] if LO[a] > LO[b] else LO[b])
        return v if v > 0 else 0

    best = [0.0] * N
    parent = [-1] * N
    running = [0.0] * N
    running_at = [-1] * N
    neg = -math.inf
    for i in range(N):
        take = 0.0
        frm = -1
        lo_i = LO[i]
        cut = bisect.bisect_right(HI, lo_i - near, 0, i)
        if cut > 0 and running[cut - 1] + far_bits > take:
            take = running[cut - 1] + far_bits
            frm = running_at[cut - 1]
        lim = lo_i + reach
        gi = GR[i]
        j = cut
        while j < i and HI[j] <= lim:
            if GR[j] != gi:
                if jn:
                    gap = lo_i - HI[j]
                    bn = 0
                    while bn < 10 and gap > edges[bn]:
                        bn += 1
                    arr = 0 if ST[j] == ST[i] else (1 if ST[j] < 0 else 2)
                    value = best[j] + jn[arr * JUNCTION_BINS + bn]
                else:
                    value = best[j]
                if value > take and overlap(j, i) <= allowed(j, i):
                    a = parent[j]
                    clear = True
                    while a != -1 and HI[a] > lo_i:
                        if GR[a] == gi or overlap(a, i) > allowed(a, i):
                            clear = False
                            break
                        a = parent[a]
                    if clear:
                        take = value
                        frm = j
            j += 1
        best[i] = WT[i] + take
        parent[i] = frm
        prev_run = running[i - 1] if i > 0 else neg
        if best[i] > prev_run:
            running[i] = best[i]
            running_at[i] = i
        else:
            running[i] = prev_run
            running_at[i] = running_at[i - 1] if i > 0 else -1
    at = -1
    for b in range(N):
        if at == -1 or best[b] > best[at]:
            at = b
    taken = []
    chain = []
    while at != -1:
        taken.append((GR[at], int(node_rows[at])))
        chain.append((LO[at], LN[at], ST[at]))
        at = parent[at]
    # ring ORFs that cross the origin, by score
    chosen = {gi for gi, _ in taken}
    ring = []
    for gi in ranked_groups:
        r = int(row_lists[offs[gi]])
        if not shadow[r] and score[r] > ms and o.lo[r] + o.length[r] > n:
            ring.append((gi, r))
    ring.sort(key=lambda x: -score[x[1]])
    for gi, r in ring:
        if gi in chosen:
            continue
        rl, rL, rs = int(o.lo[r]), int(o.length[r]), int(o.strand[r])
        ok = True
        for (cl, cL, cs) in chain:
            if ring_overlap(n, cl, cL, rl, rL) > allowed_overlap(cs, cl, cL, rs, rl, rL, cfg):
                ok = False
                break
        if ok:
            chain.append((rl, rL, rs))
            taken.append((int(gi), r))
    inside = {gi for gi, _ in taken}
    rest = [gi for gi in range(len(offs) - 1) if gi not in inside]
    return taken, rest


def find_genes(bases: bytes, circular: bool, cfg: Settings | None = None):
    """`genefinder::find`: by `cfg.mode`. None where Rust answers «not enough data»."""
    cfg = cfg or Settings()
    m = Molecule(bases, circular)
    groups = make_groups(find_orfs(m, cfg))
    hexes = {s: hexamer_array(m, s) for s in (1, -1)}
    ready = lambda: find_pretrained(m, groups, cfg, hexes, ready_models())
    if cfg.mode == "single":
        return find_self(m, groups, cfg, hexes)
    if cfg.mode == "pretrained":
        return ready() or find_self(m, groups, cfg, hexes)
    if cfg.mode != "auto":
        raise ValueError(f"unknown mode {cfg.mode!r}")
    if m.n < AUTO_SELF_TRAINING:
        pred = ready()
        if pred is not None:
            return pred
    return find_self(m, groups, cfg, hexes) or ready()


def find_self(m: Molecule, groups: Groups, cfg: Settings, hexes):
    """The self-trained finder: two passes of training on the molecule itself."""
    model = train(m, groups, cfg)
    if model is None:
        return None
    pred = predict(m, groups, model, cfg, [], hexes)
    for _ in range(1, max(cfg.passes, 1)):
        chosen = Orfs(np.array([x[1] for x in pred.genes], dtype=np.int64), np.array([x[2] for x in pred.genes], dtype=np.int64),
                      np.array([x[0] for x in pred.genes], dtype=np.int64), np.array([x[3] for x in pred.genes], dtype=np.int64))
        model2 = build_model(m, chosen, cfg)
        if model2 is None:
            break
        prev = [(x[0], x[1], x[2], x[3]) for x in pred.genes]
        pred = predict(m, groups, model2, cfg, prev, hexes)
    return pred
