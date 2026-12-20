"""
Inspect taper angle
===================

The taper-angle quantity is the magnitude of the sampled radius slope, ``|dr/dz|``.
Compare two heating lengths before choosing a profile for an optical calculation.
"""

import matplotlib.pyplot as plt
from SuPyMode import ureg
from SuPyMode import Taper

# %%
fig, ax = plt.subplots()
for heating_length_mm in (4, 10):
    heating = heating_length_mm * ureg.millimeter
    profile = Taper(
        initial_radius=62.5 * ureg.micrometer,
        n_point=200,
        symmetric=False,
        add_end_of_taper_section=False,
    )
    profile.add_taper_segment(
        alpha=0.2, initial_heating_length=heating, stretching_length=4 * ureg.millimeter
    )
    profile.initialize()
    ax.plot(profile.distance * 1e3, profile.taper_angle, label=f"{heating_length_mm:g} mm")
ax.set(xlabel="Distance (mm)", ylabel="Radius slope |dr/dz|")
ax.legend(title="Heating length")
plt.show()
