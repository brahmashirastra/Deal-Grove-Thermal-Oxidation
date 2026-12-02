"""Error and warning types of the public API (Vol I ch02, Public API)."""
from __future__ import annotations


class RefusalError(ValueError):
    """Raised when an input lies outside a source's stated range; a ValueError so v1 guards still catch it."""


class ExtrapolationWarning(UserWarning):
    """Emitted when a result relies on a parameter set outside the range it was measured over."""
