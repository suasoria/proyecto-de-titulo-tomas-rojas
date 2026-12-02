"""Nucleic-acid thermodynamics through NUPACK 4.0.2: the sequence-level layer.

Wraps the NUPACK Python package with DNA parameters and exposes the handful of
quantities the leak oracle needs:

  eval_pairs()      free energy of ONE explicitly given secondary structure of one or
                    several strands (nearest-neighbour model). This is what the
                    leak-pathway landscape is built from.
  ensemble_energy() ensemble free energy -RT ln Z of a strand or a complex.
  mfe()             minimum-free-energy structure and its energy.
  prob_unpaired()   equilibrium probability that a stretch of one strand is unpaired
                    (used for toehold accessibility), see the note below.

Energy model. These settings are shared with Multistrand (suasor.kinetics), so that the
equilibrium proxy used in the search and the kinetic check on finalists describe the
same energy landscape:

  parameter file  dna04-nupack3   the file Multistrand 2.2 loads (Options.parameter_file)
  ensemble        some-nupack3    Multistrand dangles = 1 ("some")
  temperature     from the circuit (20 C for the seesaw AND gate)
  salt            12.5 mM Mg2+ (the seesaw buffer) with 0.05 M Na+. 0.05 M is the lowest
                  sodium NUPACK's DNA salt correction accepts; it is that floor, not a
                  measured buffer value.

NUPACK reports free energies with the strand-association penalty in mole-fraction units
(join_penalty of the parameter file). No conversion to molar units is applied.

prob_unpaired. NUPACK 4.0.2 has no constrained partition function, so the joint
probability that a whole stretch is unpaired is not available directly. It is computed
from the suboptimal structures within an energy gap of the MFE and the exact partition
function, which bound it strictly from below and above; the gap is widened until the
bounds are within 0.005 of each other and the midpoint is used. Deterministic. The
product of per-base unpaired probabilities was tried first and rejected: on random
designs it underestimated the joint probability by up to a factor of 3.7.
prob_unpaired_sampled() estimates the same quantity by Boltzmann sampling; it is
stochastic and exists only as an offline cross-check. It must not be called from the
search loop.

The import is lazy and guarded: the rest of suasor (search core, runners, the first
oracle) keeps working on a machine without NUPACK, and require() says exactly what is
missing. NUPACK is used as an installed package and is not modified.
"""
from __future__ import annotations

import math
from typing import Sequence

GAS_CONSTANT = 0.0019872036          # kcal / (mol K)
_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

REQUIRED_VERSION_PREFIX = "4.0.2"
MATERIAL = "dna04-nupack3"
ENSEMBLE = "some-nupack3"
SODIUM_M = 0.05                      # NUPACK's lower limit for the DNA salt correction
MAGNESIUM_M = 0.0125                 # seesaw buffer, 12.5 mM Mg2+

UNPAIRED_TOL = 0.005                 # prob_unpaired: bracket width to reach
UNPAIRED_GAP_START = 5.0             # kcal/mol
UNPAIRED_GAP_STEP = 1.0
UNPAIRED_GAP_MAX = 12.0

_NUPACK = None
_IMPORT_ERROR: str | None = None
_MODELS: dict = {}                   # (material, ensemble, celsius, Na, Mg) -> Model


def _load():
    global _NUPACK, _IMPORT_ERROR
    if _NUPACK is None and _IMPORT_ERROR is None:
        try:
            import nupack  # type: ignore
            _NUPACK = nupack
        except Exception as e:           # ImportError, or a broken binary wheel
            _IMPORT_ERROR = f"{type(e).__name__}: {e}"
    return _NUPACK


def available() -> bool:
    """True if the NUPACK Python package imports."""
    return _load() is not None


def version() -> str | None:
    nu = _load()
    return getattr(nu, "__version__", None) if nu else None


def require():
    """Return the nupack module or raise with an actionable message."""
    nu = _load()
    if nu is None:
        raise RuntimeError(
            "NUPACK is not importable in this interpreter "
            f"({_IMPORT_ERROR}). Install NUPACK {REQUIRED_VERSION_PREFIX}.x into the same "
            "environment that runs suasor (see SETUP_ARCH.md, section 4).")
    v = version() or "unknown"
    if not v.startswith(REQUIRED_VERSION_PREFIX):
        raise RuntimeError(
            f"NUPACK {v} is installed, but suasor needs {REQUIRED_VERSION_PREFIX}.x: "
            "Multistrand 2.2 uses the 4.0.2 energy model, and the equilibrium proxy "
            "must use the same one (see SETUP_ARCH.md, last section).")
    for need in ("Model", "Structure", "structure_energy", "pfunc", "subopt", "mfe",
                 "sample"):
        if not hasattr(nu, need):
            raise RuntimeError(f"NUPACK {v} lacks `nupack.{need}`.")
    return nu


def revcomp(seq: str) -> str:
    """Reverse complement, 5'->3' in and out."""
    return seq.translate(_COMPLEMENT)[::-1]


def model(temperature_c: float = 20.0, material: str = MATERIAL,
          ensemble: str = ENSEMBLE, sodium: float = SODIUM_M,
          magnesium: float = MAGNESIUM_M):
    """A nupack.Model for these conditions, built once per process and reused."""
    key = (material, ensemble, float(temperature_c), float(sodium), float(magnesium))
    m = _MODELS.get(key)
    if m is None:
        nu = require()
        m = nu.Model(material=material, ensemble=ensemble, celsius=float(temperature_c),
                     sodium=float(sodium), magnesium=float(magnesium))
        _MODELS[key] = m
    return m


class Thermo:
    """NUPACK with DNA parameters at one set of conditions.

    temperature_c  degrees Celsius. The seesaw rate constants were fitted at 20 C.
    ensemble, sodium, magnesium, material: see the module docstring. The defaults are
                   the settings chosen for the project; change them only together with
                   the Multistrand settings in suasor.kinetics.

    Strand sequences are always written 5'->3'. A complex is a list of strands; a
    structure is given as base pairs ((strand index, position), (strand index,
    position)), positions 0-based within the strand, and must be nested when the
    strands are laid out in the order given.
    """

    _CACHE_MAX = 500_000

    def __init__(self, temperature_c: float = 20.0, ensemble: str = ENSEMBLE,
                 sodium: float = SODIUM_M, magnesium: float = MAGNESIUM_M,
                 material: str = MATERIAL):
        self.nu = require()
        self.temperature_c = float(temperature_c)
        self.ensemble = ensemble
        self.sodium = float(sodium)
        self.magnesium = float(magnesium)
        self.material = material
        self.model = model(self.temperature_c, material, ensemble, self.sodium,
                           self.magnesium)
        self.RT = GAS_CONSTANT * (273.15 + self.temperature_c)
        self.calls = 0                   # NUPACK calls actually made (cache misses)
        self._energy: dict = {}          # (strands, structure) -> kcal/mol
        self._unpaired: dict = {}        # (strand, lo, hi) -> joint unpaired probability
        self._z: dict = {}               # strand -> partition function
        self.unpaired_max_width = 0.0    # widest bracket returned by prob_unpaired
        self.unpaired_unconverged = 0    # prob_unpaired calls that hit UNPAIRED_GAP_MAX

    # -- helpers -------------------------------------------------------------

    @staticmethod
    def dotbracket(strands: Sequence[str], pairs) -> str:
        """Dot-paren-plus string ('+' between strands) for the given pairs."""
        lens = [len(s) for s in strands]
        off = [sum(lens[:i]) for i in range(len(lens))]
        st = ["."] * sum(lens)
        flat = []
        for (a, i), (b, j) in pairs:
            x, y = off[a] + i, off[b] + j
            if x > y:
                x, y = y, x
            if st[x] != "." or st[y] != ".":
                raise ValueError(f"position paired twice in structure: {(a, i)}-{(b, j)}")
            st[x], st[y] = "(", ")"
            flat.append((x, y))
        # Nesting check. Dot-paren cannot express crossing pairs: written out, they
        # silently become a different, nested structure and get that structure's energy.
        stack: list[int] = []
        for x, y in sorted(flat):
            while stack and stack[-1] < x:
                stack.pop()
            if stack and stack[-1] < y:
                raise ValueError("structure is not nested for this strand order "
                                 f"(pair {x}-{y} crosses a pair closing at {stack[-1]})")
            stack.append(y)
        out, pos = [], 0
        for ln in lens:
            out.append("".join(st[pos:pos + ln]))
            pos += ln
        return "+".join(out)

    def _remember(self, cache: dict, key, value):
        if len(cache) > self._CACHE_MAX:
            cache.clear()
        cache[key] = value
        return value

    # -- quantities ----------------------------------------------------------

    def eval_structure(self, strands: Sequence[str], structure: str) -> float:
        """Free energy (kcal/mol) of exactly this structure, given in dot-paren-plus
        notation ('&' is accepted as a strand separator too)."""
        structure = structure.replace("&", "+")
        key = (tuple(strands), structure)
        e = self._energy.get(key)
        if e is None:
            self.calls += 1
            e = float(self.nu.structure_energy(list(strands),
                                               self.nu.Structure(structure), self.model))
            self._remember(self._energy, key, e)
        return e

    def eval_pairs(self, strands: Sequence[str], pairs) -> float:
        """Free energy (kcal/mol) of exactly this structure. Strands not connected to
        the others by any pair contribute their unstructured energy, 0."""
        return self.eval_structure(strands, self.dotbracket(strands, pairs))

    def mfe(self, strands: Sequence[str]) -> tuple[str, float]:
        self.calls += 1
        r = self.nu.mfe(list(strands), model=self.model)[0]
        return str(r.structure), float(r.energy)

    def ensemble_energy(self, strands: Sequence[str]) -> float:
        """-RT ln Z over all nested structures of the strands (kcal/mol)."""
        self.calls += 1
        return float(self.nu.pfunc(list(strands), model=self.model)[1])

    def unpaired_bounds(self, seq: str, lo: int, hi: int,
                        gap: float) -> tuple[float, float, int]:
        """Strict bounds on the probability that positions lo..hi-1 of a single strand
        are all unpaired, from the structures within `gap` kcal/mol of the MFE and the
        exact partition function. Returns (lower, upper, structures enumerated)."""
        self.calls += 1
        z = self._z.get(seq)
        if z is None:
            z = self._remember(self._z, seq,
                               float(self.nu.pfunc([seq], model=self.model)[0]))
        w_un = w_all = 0.0
        n = 0
        for s in self.nu.subopt([seq], gap, self.model):
            w = math.exp(-float(s.energy) / self.RT)
            w_all += w
            n += 1
            if set(str(s.structure)[lo:hi]) <= {"."}:
                w_un += w
        low = min(1.0, w_un / z)
        return low, min(1.0, low + max(0.0, 1.0 - w_all / z)), n

    def prob_unpaired(self, seq: str, lo: int, hi: int) -> float:
        """Equilibrium probability that positions lo..hi-1 of a single strand are all
        unpaired (the joint probability, not a product of per-base probabilities).

        Adaptive suboptimal enumeration: the energy gap starts at UNPAIRED_GAP_START and
        grows by UNPAIRED_GAP_STEP until the bracket [lower, upper] is narrower than
        UNPAIRED_TOL; the midpoint is returned, so the error is at most UNPAIRED_TOL/2.
        If the bracket is still wider at UNPAIRED_GAP_MAX, the midpoint is returned and
        the case is counted in self.unpaired_unconverged (reported by describe())."""
        key = (seq, lo, hi)
        p = self._unpaired.get(key)
        if p is None:
            gap = UNPAIRED_GAP_START
            while True:
                a, b, _ = self.unpaired_bounds(seq, lo, hi, gap)
                if b - a < UNPAIRED_TOL:
                    break
                if gap >= UNPAIRED_GAP_MAX:
                    self.unpaired_unconverged += 1
                    break
                gap += UNPAIRED_GAP_STEP
            self.unpaired_max_width = max(self.unpaired_max_width, b - a)
            p = self._remember(self._unpaired, key, 0.5 * (a + b))
        return p

    def prob_unpaired_sampled(self, seq: str, lo: int, hi: int,
                              num_sample: int = 10_000) -> tuple[float, float]:
        """Joint probability that positions lo..hi-1 are all unpaired, estimated from
        num_sample Boltzmann samples. Returns (estimate, binomial standard error).
        Offline check of prob_unpaired only: stochastic, never call it in the search."""
        self.calls += 1
        samples = self.nu.sample([seq], num_sample=num_sample, model=self.model)
        hits = sum(1 for s in samples if set(str(s)[lo:hi]) <= {"."})
        p = hits / num_sample
        return p, math.sqrt(max(p * (1 - p), 0.0) / num_sample)

    def describe(self) -> dict:
        return {"engine": "NUPACK", "version": version(),
                "parameters": self.material, "ensemble": self.ensemble,
                "temperature_c": self.temperature_c,
                "sodium_M": self.sodium, "magnesium_M": self.magnesium,
                "sodium_note": "0.05 M is NUPACK's lower limit, not a measured value"
                if self.sodium == SODIUM_M else None,
                "association_units": "mole fraction (NUPACK native)",
                "prob_unpaired": {
                    "method": "adaptive suboptimal enumeration, midpoint of strict bounds",
                    "tolerance": UNPAIRED_TOL, "gap_start": UNPAIRED_GAP_START,
                    "gap_step": UNPAIRED_GAP_STEP, "gap_max": UNPAIRED_GAP_MAX,
                    "max_width_seen": self.unpaired_max_width,
                    "unconverged": self.unpaired_unconverged}}
