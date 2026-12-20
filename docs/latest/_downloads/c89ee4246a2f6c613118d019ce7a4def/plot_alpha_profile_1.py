"""
Symmetric coupler z-profile
===========================
"""

# %%
from SuPyMode import ureg
from SuPyMode import Taper
import matplotlib.pyplot as plt

profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=True, add_end_of_taper_section=True)

# %%
# Adding a first taper segment with large initial heating length (i.e. slow reduction)
profile.add_taper_segment(
    alpha=0, initial_heating_length=8 * ureg.millimeter, stretching_length=4 * ureg.millimeter
)

# %%
# Adding a first taper segment with small initial heating length (i.e. steep reduction)
profile.add_taper_segment(
    alpha=0, initial_heating_length=2 * ureg.millimeter, stretching_length=4 * ureg.millimeter
)

profile.initialize()

# %%
# Compare the radius and its slope on the same longitudinal scale.


figure, axes = plt.subplots(nrows=3, ncols=1, figsize=(10, 9))

axes[0].plot(profile.itr_list, profile.adiabatic)
axes[0].set_xlabel("Inverse taper ratio")
axes[0].set_ylabel("Relative taper rate (1/m)")

axes[1].plot(profile.distance * 1e3, profile.radius * 1e6)
axes[1].set_xlabel("Distance (mm)")
axes[1].set_ylabel("Radius (µm)")

axes[2].plot(profile.distance * 1e3, profile.taper_angle)
axes[2].set_xlabel("Distance (mm)")
axes[2].set_ylabel("Radius slope |dr/dz|")
plt.tight_layout()
plt.show()

# -
