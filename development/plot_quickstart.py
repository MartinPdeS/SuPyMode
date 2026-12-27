"""Reproduce the README figure from the quickstart simulation."""

from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
from quickstart import modes, ports, result
from SuPyMode._numerics import interp1d


def plot():
    """Plot the coherent midplane intensity and independent port projections."""
    distance = result.distance.m_as("mm")
    ratios = result.z_to_itr(result.distance)
    x = modes.grid.x * 1e6
    mid = np.argmin(abs(modes.grid.y))
    field = np.zeros((len(x), len(distance)), complex)
    for mode, amplitudes in zip(modes, result.amplitudes, strict=True):
        samples = interp1d(modes.model_parameters.itr_list, mode.field.data[:, mid].T)(ratios)
        for i, ratio in enumerate(ratios):
            field[:, i] += amplitudes[i] * np.interp(x, x * ratio, samples[:, i], left=0, right=0)

    dark, muted = "#091426", "#b8c8de"
    fig, (top, lower) = plt.subplots(2, 1, figsize=(11, 5.25), facecolor=dark, sharex=True)
    fig.subplots_adjust(left=.085, right=.95, top=.84, bottom=.14, hspace=.23)
    fig.text(.085, .907, "Power transfer between two cores", fontsize=18, weight="bold", color="white")
    fig.text(.95, .91, "1550 nm    /    4 mm taper", ha="right", fontsize=12, color=muted)
    dz = np.diff(distance)[0] / 2
    dx = np.diff(x)[0] / 2
    top.imshow(abs(field)**2, extent=(-dz, distance[-1]+dz, x[0]-dx, x[-1]+dx),
               origin="lower", aspect="auto", interpolation="bicubic", cmap="inferno")
    top.set(ylim=(-15, 15), yticks=[-10, 0, 10])
    top.set_ylabel("x (µm)", color=muted)
    lower.set_facecolor(dark)
    lower.set(xlim=(0, 4), ylim=(0, .54), yticks=[0, .25, .5])
    lower.yaxis.set_major_formatter(PercentFormatter(1))
    lower.grid(axis="y", color="#293b54")
    lower.set_xlabel("Distance along taper (mm)", color=muted)
    lower.set_ylabel("Port power", color=muted)
    for ax in (top, lower):
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=muted, length=0, pad=7)
    for i, (port, color) in enumerate(zip(ports, ("#52dded", "#ffae65"), strict=True)):
        power = result.power_for(port)
        lower.plot(distance, power, color=color, lw=2.6, linestyle="--" if i else "-")
        lower.text(4.03, power[-1], f"P{i}", color=color, weight="bold", va="center")
    fig.savefig(Path(__file__).resolve().parents[1] / "docs/images/port-transfer.png", dpi=164)


if __name__ == "__main__":
    plot()
