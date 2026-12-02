"""The v1 public namespace of `deal_grove_oxidation`, assembled from the package (O1 legacy adapter).
`import deal_grove_oxidation as dg` (scripts/legacy/) re-exports this module, so v1 code keeps working."""
from __future__ import annotations

from .capability import *  # noqa: F401,F403
from .constants import C_TO_K, K_B  # noqa: F401
from .errors import ExtrapolationWarning, RefusalError  # noqa: F401
from .kinetics import *  # noqa: F401,F403
from .recipe import *  # noqa: F401,F403
from .recipe_io import load_recipe, recipe_segments, run_recipe, validate_recipe  # noqa: F401
from .sensitivity import *  # noqa: F401,F403
from .thin import *  # noqa: F401,F403
