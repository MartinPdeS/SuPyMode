"""Shared TypedUnit registry and validators.

Dimensional inputs require quantities from the shared registry. Numerical
outputs and native calculations use SI magnitudes. Refractive indices and
taper ratios require plain numbers.
"""

from TypedUnit import (
    Angle,
    Finite,
    Length,
    Matrix,
    NoUnit,
    Positive,
    Quantity,
    Scalar,
    Vector,
    unit_validator,
    ureg,
    validate_annotation,
    validate_quantity,
)

__all__ = [
    "Angle",
    "Finite",
    "Length",
    "Matrix",
    "NoUnit",
    "Positive",
    "Quantity",
    "Scalar",
    "Vector",
    "unit_validator",
    "ureg",
    "validate_annotation",
    "validate_quantity",
]
