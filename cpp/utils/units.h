#pragma once
#include <pybind11/pybind11.h>
#include <string>

/** Validate through TypedUnit, then extract canonical numerical magnitudes.
 * An empty unit denotes a plain numerical input. A rank of -1 accepts any
 * shape. Ranks of 0, 1, and 2 select Scalar, Vector, and Matrix respectively.
 */
pybind11::object numerical_input(pybind11::handle value, const std::string &unit,
                                 const std::string &name, int rank = -1, bool positive = false);
