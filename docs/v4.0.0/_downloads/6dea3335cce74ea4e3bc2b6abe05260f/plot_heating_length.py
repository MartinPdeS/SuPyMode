"""
Compare heating lengths
=======================

For the same stretch, a longer hot zone produces a gentler radius reduction.
Heating lengths are specified in millimetres. The sampled radius is
normalised to its initial value.
"""

import matplotlib.pyplot as plt
from SuPyMode import Taper, ureg

# %%
fig, ax = plt.subplots()
for heating_length_mm in (4, 8, 12):
    heating_length = heating_length_mm * ureg.millimeter
    taper = Taper(
        initial_radius=1 * ureg.meter, symmetric=False, add_end_of_taper_section=False
    )
    taper.add_taper_segment(
        alpha=0.2, initial_heating_length=heating_length, stretching_length=4 * ureg.millimeter
    )
    taper.initialize()
    ax.plot(
        taper.distance * 1e3, taper.itr_list, label=f"{heating_length_mm:g} mm"
    )
ax.set(
    xlabel="Distance (mm)",
    ylabel="Inverse taper ratio",
    title="Effect of heating length",
)
ax.legend(title="Heating length")
plt.show()
