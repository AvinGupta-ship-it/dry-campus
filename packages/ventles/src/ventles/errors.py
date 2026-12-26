"""Exceptions raised by ventles."""


class VentlesError(Exception):
    """Base class."""


class CaseError(VentlesError, ValueError):
    """A case definition is inconsistent or cannot be resolved on its grid."""


class ConvergenceError(VentlesError, RuntimeError):
    """The integration diverged or stopped before the averaging window was complete."""
