from SuPyMode import ureg
from SuPyMode import Taper
import matplotlib.pyplot as plt

figure, ax = plt.subplots(1, 1)

for n, heating_length_mm in enumerate((2, 4, 8)):
    heating_length = heating_length_mm * ureg.millimeter

    profile = Taper(
        initial_radius=62.5 * ureg.micrometer,
        label=f"Initial length: {heating_length_mm} mm",
        symmetric=False,
        add_end_of_taper_section=False,
    )

    profile.add_taper_segment(
        alpha=0, initial_heating_length=heating_length, stretching_length=20 * ureg.millimeter
    )

    profile.initialize()

    ax.plot(profile.distance * 1e3, profile.radius * 1e6, color=f"C{n}", label=profile.label)

ax.set(xlabel="Distance (mm)", ylabel="Radius (µm)")
ax.legend()
plt.show()
