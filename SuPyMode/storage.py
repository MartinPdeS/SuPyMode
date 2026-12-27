"""Incremental FEM output with fixed memory for modal fields."""

from dataclasses import dataclass
from pathlib import Path
import numpy as np


@dataclass(kw_only=True)
class SliceStore:
    """Collect accepted samples in tracking order before the final beta sort."""

    policy: str
    stride: int
    directory: object
    callback: object

    def __post_init__(self):
        if self.policy not in ("disk", "observables", "checkpoints", "streaming"):
            raise ValueError("Unknown storage policy.")
        if self.policy == "disk":
            if self.directory is None:
                raise ValueError("Disk storage needs a new storage_path directory.")
            self.directory = Path(self.directory)
            self.directory.mkdir(parents=True, exist_ok=False)
        if self.policy == "streaming" and not callable(self.callback):
            raise ValueError("Streaming needs an on_slice callback.")
        if type(self.stride) is not int or self.stride < 1:
            raise ValueError("Use a positive checkpoint_stride.")
        self.checkpoints = {}
        self.overlaps = {}
        self.last = {}

    def append(self, *, solver, sample, sector, step):
        """Integrate interface terms before discarding the accepted nodal fields."""
        fields = np.zeros((len(solver.space.points), sample.fields.shape[1]))
        fields[solver.interior] = sample.fields
        overlap = fields.T @ (solver.basis.dilation @ fields)
        self.overlaps.setdefault(sector, []).append(overlap)
        fields /= sample.ratio
        if self.policy == "disk":
            with (self.directory / f"sector-{sector}.bin").open("ab") as stream:
                fields.T.tofile(stream)
        if self.policy == "checkpoints":
            if not step % self.stride:
                self.checkpoints[sector, step] = fields
            self.last[sector] = fields
        if self.policy == "streaming":
            self.callback(sector=sector, step=step, ratio=sample.ratio, fields=fields, beta=sample.beta.copy())

    def finalize(self, *, sector, shape):
        """Return a read-only (slice, tracked mode, node) view or no fields."""
        self.overlaps[sector] = np.stack(self.overlaps[sector])
        if self.policy == "disk":
            return np.memmap(self.directory / f"sector-{sector}.bin", dtype=float, mode="r", shape=shape)
        if self.policy == "checkpoints":
            self.checkpoints[sector, shape[0] - 1] = self.last.pop(sector)
        return None


def dataset(*, modes, include_fields=False):
    """Build an xarray dataset on a common modal grid with SI metadata."""
    import xarray as xr

    ratios = modes.model_parameters.itr_list
    variables = {
        "effective_index": (("mode", "itr"), np.stack([m.index.data for m in modes])),
        "beta": (("mode", "itr"), np.stack([m.beta.data for m in modes]), {"units": "1/m"}),
    }
    coupling = np.zeros((len(modes), len(modes), len(ratios)), complex)
    for i, first in enumerate(modes):
        for j in range(i + 1, len(modes)):
            coupling[i, j] = first.normalized_coupling.get_values(modes[j])
            coupling[j, i] = -coupling[i, j]
    variables["normalized_coupling"] = (("mode", "other_mode", "itr"), coupling)
    coordinates = {"mode": [m.label for m in modes], "other_mode": [m.label for m in modes], "itr": ratios}
    if include_fields:
        variables["field"] = (
            ("mode", "itr", "y", "x"),
            np.stack([mode.field.data for mode in modes]),
            {"units": "1/m"},
        )
        for axis in ("x", "y"):
            coordinates[axis] = (axis, getattr(modes.grid, axis), {"units": "m"})
    return xr.Dataset(
        variables, coords=coordinates, attrs={"wavelength_meter": float(modes.model_parameters.wavelength)}
    )
