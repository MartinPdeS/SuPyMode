"""
Symmetric coupler z-profile
===========================
"""

# %%
import matplotlib.pyplot as plt
from SuPyMode import Taper, ureg

profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=True, add_end_of_taper_section=True)
for heating_length in (8, 2):
    profile.add_taper_segment(
        alpha=0, initial_heating_length=heating_length * ureg.millimeter, stretching_length=4 * ureg.millimeter
    )
profile.initialize()

# %%
# Compare all three quantities at the same axial positions.
figure, axes = plt.subplots(3, 1, sharex=True, layout="constrained")
for axis, values, label in zip(axes, (profile.radius * 1e6, profile.taper_angle, profile.adiabatic),
                               ("Radius (µm)", "Slope |dr/dz|", "Relative rate (1/m)"), strict=True):
    axis.plot(profile.distance * 1e3, values)
    axis.set_ylabel(label)
axes[-1].set_xlabel("Distance (mm)")
plt.show()
