"""Test path setup: the package from src/ (when not installed) and scripts/legacy for the v1 adapters
(`import deal_grove_oxidation`, `import oed`) and their helper modules; nothing in src/ imports them."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
for p in (ROOT / "src", ROOT / "scripts" / "legacy"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
