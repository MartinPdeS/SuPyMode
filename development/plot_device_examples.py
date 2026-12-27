"""Reproduce the three README experiments with Python 3.12+ and SuPyMode 5."""

from dataclasses import replace
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter
import numpy as np
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Port, WavelengthSweep, ureg
from quickstart import modes, ports, solver, taper

DARK, TEXT, MUTED = "#091426", "#f7fbff", "#b8c8de"
CYAN, ORANGE = "#52dded", "#ffae65"
IMAGES = Path(__file__).resolve().parents[1] / "docs" / "images"


def canvas(*, title, subtitle, height):
    """Use a fixed palette so plots remain legible on either GitHub theme."""
    fig = plt.figure(figsize=(11, height), facecolor=DARK)
    fig.text(0.055, 1 - 0.46 / height, title, color=TEXT, weight="bold", fontsize=18)
    fig.text(0.95, 1 - 0.46 / height, subtitle, color=MUTED, ha="right", fontsize=12)
    return fig


def parity():
    """Orient both real modes to be positive under projection on port zero."""
    fields = np.stack([mode.field.data[0] for mode in modes])
    weights = ports[0].project(modes=modes, ratio=1.0).real
    components = fields * weights[:, None, None]
    fig = canvas(title="Two supermodes form one launch", subtitle="Signed field   /   1550 nm", height=3.45)
    cmap = LinearSegmentedColormap.from_list("phase", [CYAN, "#101e33", ORANGE])
    limit = abs(components.sum(axis=0)).max()
    labels = ["Even mode", "Odd mode", "Projected launch"]
    for i, field in enumerate([*components, components.sum(axis=0)]):
        ax = fig.add_axes([0.047 + 0.318 * i, 0.19, 0.269, 0.59])
        ax.imshow(
            field, origin="lower", cmap=cmap, vmin=-limit, vmax=limit, aspect="equal", interpolation="bicubic"
        )
        ax.set_ylim(10, 50)
        ax.set_axis_off()
        fig.text(0.181 + 0.318 * i, 0.105, labels[i], ha="center", color=TEXT, fontsize=12)
    for x, symbol in ((0.34, "+"), (0.658, "=")):
        fig.text(x, 0.48, symbol, color=MUTED, fontsize=24, va="center", ha="center")
    fig.savefig(IMAGES / "port-parity.png", dpi=164)
    plt.close(fig)


def broadband():
    """Compare the original and fitted profiles at the same five wavelengths."""
    waves = np.linspace(1540, 1560, 5)
    spectrum = WavelengthSweep(solver=solver, wavelengths=waves * ureg.nm).solve()
    targets = [0.30, 0.20]
    design = spectrum.optimize_taper(
        input_port=ports[0], output_ports=ports, target_power=targets, maximum_length=4 * ureg.mm
    )
    baseline = spectrum.transmission(taper=taper, inputs=ports[:1], outputs=ports, method="adaptive_magnus")[
        :, :, 0
    ]
    print(design.status, design.power)
    fig = canvas(
        title="One taper for five wavelengths", subtitle="Power collected from a port 0 launch", height=4.2
    )
    for i, (color, target) in enumerate(zip((CYAN, ORANGE), targets, strict=True)):
        ax = fig.add_axes([0.092 + 0.485 * i, 0.23, 0.37, 0.52], facecolor=DARK)
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=MUTED, length=0, pad=7)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set(ylim=(0, 0.50), yticks=[0, 0.1, 0.2, 0.3, 0.4, 0.5], xticks=waves)
        ax.set_title(f"Port {i}", loc="left", color=color, weight="bold", pad=9)
        ax.grid(axis="y", color="#26364f")
        ax.axhline(target, color=TEXT, ls=":", lw=1.6, label="Target")
        ax.plot(waves, baseline[:, i], "o--", color=MUTED, lw=1.5, label="Original")
        ax.plot(waves, design.power[:, i], "o-", color=color, lw=2.2, label="Fitted")
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, -0.44),
            frameon=False,
            ncol=3,
            labelcolor=TEXT,
            columnspacing=1.4,
        )
    fig.text(0.52, 0.04, "Wavelength (nm)", ha="center", color=MUTED, fontsize=11)
    fig.savefig(IMAGES / "port-spectrum.png", dpi=164)
    plt.close(fig)


def routing():
    """Label the seven ports by their actual FiberBundle coordinates."""
    fiber = Fiber.from_catalog(name="SMF28")
    bundle = FiberBundle.hexagonal(
        center=fiber,
        surrounding=fiber,
        rings=1,
        fusion_degree=0.4,
        scale=0.15,
        pitch_scale=0.15,
        core_scale=0.15,
    )
    seven = replace(solver, cross_section=bundle, n_modes=7, n_slices=7, slice_algorithm="linear").solve()
    if not seven.validate().passed:
        raise RuntimeError("Inspect mode tracking before rendering.")
    channels = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(7)]
    device = bundle.taper(length=4e-3, waist_ratio=0.97)
    transfer = seven.port_transfer(taper=device, inputs=channels, outputs=channels, method="adaptive_magnus")
    fig = canvas(
        title="Where does each launch go?", subtitle="Seven cores   /   1550 nm   /   4 mm", height=5.1
    )
    layout = fig.add_axes([0.035, 0.13, 0.404, 0.67])
    layout.set_aspect("equal")
    layout.axis("off")
    outline = bundle.geometry[0]
    x, y = np.array(outline.exterior.coords).T * 1e6
    layout.fill(x, y, color="#142942", edgecolor="#527193", lw=1.4)
    for i, (cx, cy) in enumerate(bundle.geometry[1] * 1e6):
        layout.add_patch(plt.Circle((cx, cy), 4.3, color=ORANGE if i == 1 else CYAN if i == 6 else "#304965"))
        layout.text(
            cx,
            cy,
            str(i),
            ha="center",
            va="center",
            color=DARK if i in (1, 6) else TEXT,
            weight="bold",
            fontsize=13,
        )
    layout.set_title("Port positions", color=MUTED, pad=8)
    ax = fig.add_axes([0.48, 0.13, 0.49, 0.665])
    cmap = LinearSegmentedColormap.from_list("power", [DARK, "#214666", CYAN])
    power = transfer.power * 100
    ax.imshow(power, cmap=cmap, vmin=0, vmax=power.max())
    ax.set_xticks(range(7))
    ax.set_yticks(range(7))
    ax.tick_params(colors=MUTED, length=0, pad=6)
    ax.spines[:].set_visible(False)
    ax.set_xlabel("Input port", color=MUTED)
    ax.set_ylabel("Output port", color=MUTED)
    ax.set_title("Collected power (% of incident)", color=MUTED, pad=8)
    for (row, col), value in np.ndenumerate(power):
        ax.text(
            col,
            row,
            f"{value:.1f}",
            color=DARK if value > 18 else TEXT,
            ha="center",
            va="center",
            fontsize=10,
        )
    ax.add_patch(plt.Rectangle((0.5, 5.5), 1, 1, fill=False, edgecolor=ORANGE, lw=2, clip_on=False))
    fig.savefig(IMAGES / "seven-port-routing.png", dpi=164)
    plt.close(fig)


if __name__ == "__main__":
    parity()
    routing()
    broadband()
