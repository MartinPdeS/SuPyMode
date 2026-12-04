from SuPyMode import ureg
from SuPyMode import Taper
from SuPyMode.plotter import generate_propagation_gif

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

generate_propagation_gif(taper=profile)
