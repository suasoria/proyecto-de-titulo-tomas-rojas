"""Problem-specific oracle plugins for the suasor.search core.

Each module here exposes a class satisfying suasor.search.Oracle: a `.space` ParamSpace
and an `.evaluate(candidate) -> Eval`. The search loops in suasor.search never import
anything from this package - the dependency runs one way only.

  seesaw_and  gate-discovery / parameter search: does the Layer-1 CRN of the Qian &
              Winfree seesaw AND gate reproduce the AND truth table?
"""
from .seesaw_and import SeesawAndOracle  # noqa: F401

# seesaw_leak needs NUPACK at construction time, not at import time, so importing
# this package stays safe on a machine without it.
from .seesaw_leak import SeesawLeakOracle  # noqa: F401,E402
