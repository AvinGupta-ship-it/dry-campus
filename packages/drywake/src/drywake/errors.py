"""Typed errors."""


class DrywakeError(Exception):
    """Base class of package errors."""


class DomainError(DrywakeError, ValueError):
    """An input lies outside the range in which the model is valid."""


class UnitError(DrywakeError, ValueError):
    """A magnitude indicates that a value was given in the wrong unit."""


class ProvenanceError(DrywakeError, ValueError):
    """Data lack the identifiers needed to establish their origin."""


class ConvergenceError(DrywakeError, RuntimeError):
    """An iteration or sampler did not converge."""
