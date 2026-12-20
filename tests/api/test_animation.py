"""Coherent propagation frames and standalone Plotly export."""
from types import SimpleNamespace
import numpy as np
import pytest
from SuPyMode import Propagation, ureg


@pytest.fixture
def propagation():
    """Two modes with a taper-dependent field and known relative phases."""
    axes = np.array([-1., 1.]) * 1e-6
    fields = np.ones((2, 2, 2))
    fields[1] *= 3
    basis = SimpleNamespace(
        grid=SimpleNamespace(x=axes, y=axes),
        model_parameters=SimpleNamespace(itr_list=np.array([1., 0.5])),
        supermodes=[SimpleNamespace(field=SimpleNamespace(data=data)) for data in (fields, np.ones_like(fields))],
    )
    return Propagation(mode_set=basis, distance=np.arange(3) * ureg.millimeter,
                       taper=None, amplitudes=np.array([[1, 1, 1], [-1, 1j, 1]]),
                       z_to_itr=lambda position: 1 - position * 250)


def test_coherent_frames(propagation, tmp_path):
    """Sum fields before squaring and normalize all frames to one peak."""
    path = tmp_path / "view.html"
    figure = propagation.animate_3d(filename=path, frames=3, fps=15)
    assert "Plotly.addFrames" in path.read_text(encoding="utf-8")
    assert len(figure.frames) == 3
    for frame, expected in zip(figure.frames, [0, 5 / 16, 1], strict=True):
        np.testing.assert_allclose(frame.data[0].z, expected)
    np.testing.assert_allclose(figure.frames[1].data[0].x, [-0.75, 0.75])
    np.testing.assert_allclose(figure.frames[-1].data[1].x, [2, 2])
    sampled = propagation.animate_3d(frames=2)
    assert len(sampled.frames) == 2
    np.testing.assert_allclose(sampled.frames[-1].data[0].z, 1)


@pytest.mark.parametrize("options", [{"frames": 1}, {"fps": 0}, {"filename": "test.mov"}])
def test_invalid_animation(propagation, options):
    """Reject unsupported export settings before starting the renderer."""
    with pytest.raises(ValueError):
        propagation.animate_3d(**options)
