"""SuPyMode documentation using the shared MartinPdeS-docs configuration."""

from pathlib import Path
import sys

from martinpdes_docs import configure


package_name = "SuPyMode"
docs_source = Path(__file__).resolve().parent
sys.path.insert(0, str(docs_source))

gallery_sections = ["workflow", "fibers", "couplers", "alpha_profile", "propagation", "numerics", "validation"]

globals().update(
    configure(
        project=package_name,
        package=package_name,
        version="auto",
        author="Martin Poinsinet de Sivry-Houle",
        repository=f"MartinPdeS/{package_name}",
        logo="../images/logo-light.svg",
        html_theme_options={"logo": {"image_dark": "../images/logo-dark.svg"}},
        favicon="_static/favicon.png",
        prefer_installed_package=True,
        docs_root=docs_source.parent,
        profile="scientific-gallery",
        gallery_sections=gallery_sections,
        gallery_default_thumb=str(docs_source / "_static" / "gallery-default.png"),
        gallery_options={
            "image_scrapers": ("matplotlib", "pyvista"),
            # The scraper already renders figures. Keep other outputs, including interactive HTML.
            "ignore_repr_types": r"\bmatplotlib\.figure\.Figure\b",
            "abort_on_example_error": True,
            "remove_config_comments": True,
        },
        extension_additions=["pyvista.ext.plot_directive"],
        logo_text="",
        logo_alt_text="SuPyMode logo",
        autodoc_default_options={
            "members": True,
            "exclude-members": "__annotations__",
            "member-order": "bysource",
        },
    )
)

# Ignore generated pages from removed examples in incremental checkouts.
for page in (docs_source / "gallery").glob("*/*.rst"):
    section = page.parent.name
    example = docs_source.parent / "examples" / section / page.with_suffix(".py").name
    if section not in gallery_sections or (page.stem.startswith("plot_") and not example.exists()):
        exclude_patterns.append(page.relative_to(docs_source).as_posix())

napoleon_custom_sections = [("Extra Parameters", "params_style")]
autosectionlabel_maxdepth = 1


from _docstrings import normalize_plot_docstrings


def setup(app):
    """Prepare decorator-added parameter sections before Napoleon processes them."""
    app.connect("autodoc-process-docstring", normalize_plot_docstrings, priority=100)
