"""
Add a constant waist
====================

A constant section after the taper models a uniform waist. The mirror option
produces an output transition with the same radius profile as the input.
"""

import matplotlib.pyplot as plt
from SuPyMode import ureg
from SuPyMode import Taper

profile = Taper(
    initial_radius=62.5 * ureg.micrometer, symmetric=True, add_end_of_taper_section=False
)
profile.add_taper_segment(
    alpha=0.2, initial_heating_length=8 * ureg.millimeter, stretching_length=4 * ureg.millimeter
)
profile.add_constant_segment(length=2 * ureg.millimeter)
profile.initialize()

# %%
fig, ax = plt.subplots()
ax.plot(profile.distance * 1e3, profile.radius * 1e6)
ax.set(xlabel="Distance (mm)", ylabel="Radius (µm)", title="Symmetric taper with waist")
plt.show()
