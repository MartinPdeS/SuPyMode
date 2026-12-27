"""Conforming triangular discretization of lossless material regions."""
from dataclasses import dataclass
import numpy
import shapely
from FiberFusing.coordinate_system import CoordinateSystem



@dataclass(frozen=True, kw_only=True)
class FittedSection:
    """Cartesian output samples and one refractive index per linear triangle."""

    coordinate_system: CoordinateSystem
    mesh: numpy.ndarray
    element_index: numpy.ndarray


def fit_interfaces(*, bundle, wavelength, grid):
    """Fit polygon interfaces and return Cartesian output data and a linear OptiFEM space.

    All topology operations use a unit square to avoid SI-scale roundoff.
    The returned node coordinates are in metres from the lower left corner.
    """
    try:
        import OptiFEM
    except ImportError as error:
        raise ImportError("Install SuPyMode[fem] to use FiniteElement.") from error

    if bundle.diffusion:
        raise ValueError("Diffused bundles require FiniteDifference sampling.")
    regions = bundle.material_regions(wavelength=wavelength)
    left, bottom, right, top = regions[1].polygon.bounds
    width = max(right - left, top - bottom) + 2 * grid.padding.m_as("meter")
    origin = numpy.array([left + right, bottom + top]) / 2 - width / 2
    axes = CoordinateSystem(nx=grid.resolution, ny=grid.resolution, x_min=origin[0], y_min=origin[1],
                            x_max=origin[0] + width, y_max=origin[1] + width)
    maximum = grid.maximum_element_size
    minimum = grid.minimum_element_size
    if minimum is not None:
        intervals = int(numpy.ceil(width / minimum.m_as("meter")))
    elif maximum is not None:
        intervals = int(numpy.ceil(width / maximum.m_as("meter"))) * 2**grid.refinement_levels
    else:
        intervals = (grid.resolution - 2) // grid.element_order + 1
    if grid.refinement_levels >= intervals.bit_length():
        raise ValueError("Too many refinement_levels for this FEM resolution.")
    coarse = int(numpy.ceil(intervals / 2**grid.refinement_levels))
    if maximum is not None:
        limit = maximum.m_as("meter") / width
        coarse = int(numpy.ceil(numpy.sqrt(2) / limit))
    boundary = shapely.box(0, 0, 1, 1).boundary.segmentize(1 / coarse)
    curves = [boundary]
    polygons = []
    core_points = []
    samples = numpy.full((grid.resolution, grid.resolution), regions[0].index, dtype=float)
    for region in regions[1:]:
        # The Cartesian map is only for display and export.
        inside = shapely.contains_xy(region.polygon, axes.x_vector[None, :], axes.y_vector[:, None])
        samples[inside] = region.index
        polygon = shapely.transform(region.polygon, lambda xy: (xy - origin) / width)
        xmin, ymin, xmax, ymax = polygon.bounds
        # Keep small cores even when they lie entirely between output samples.
        tolerance = min(0.25 / intervals**2, min(xmax - xmin, ymax - ymin) / 256)
        if grid.boundary_tolerance is not None:
            tolerance = min(tolerance, grid.boundary_tolerance.m_as("meter") / width)
        polygon = shapely.set_precision(polygon.simplify(tolerance), 1e-12)
        if region.ellipse is not None:
            x, y, rx, ry = region.ellipse
            centre = (numpy.array([x, y]) - origin) / width
            radii = numpy.array([rx, ry]) / width
            # Resolve the field within sub-grid cores and just outside the jump.
            # An empty circular interior would triangulate as a fan of thin ears.
            if radii.max() < 3 / coarse:
                angle = numpy.arange(16) * numpy.pi / 8
                offsets = numpy.column_stack((numpy.cos(angle), numpy.sin(angle))) * radii
                core_points.extend((centre[None, :], centre + 0.5 * offsets, centre + 1.5 * offsets))
        polygons.append(polygon)
        curves.append(polygon.boundary.segmentize(1 / intervals))

    # Node touching boundaries and holes before recovering constrained edges.
    interfaces = shapely.union_all(curves, grid_size=1e-12)
    lines = shapely.get_parts(interfaces)
    vertices, owners = shapely.get_coordinates(lines, return_index=True)
    points, inverse = numpy.unique(vertices, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    edges = numpy.column_stack((inverse[:-1], inverse[1:]))[numpy.diff(owners) == 0]
    if core_points:
        candidates = numpy.unique(numpy.vstack(core_points), axis=0)
        candidates = candidates[((candidates > 0) & (candidates < 1)).all(axis=1)]
        # Exclude points on or very near any interface, including nested layers.
        clearance = shapely.distance(shapely.points(candidates), interfaces)
        points = numpy.vstack((points, candidates[clearance > 1e-8]))
    axis = numpy.arange(1, coarse) / coarse
    interior = numpy.stack(numpy.meshgrid(axis, axis), axis=-1).reshape(-1, 2)
    tree = shapely.STRtree(shapely.points(points))
    distance = shapely.distance(shapely.points(interior), tree.geometries[tree.nearest(shapely.points(interior))])
    points = numpy.vstack((points, interior[distance > 0.6 / coarse]))

    # Split any constraint missing from the Delaunay graph. Never silently
    # assign a single material to a triangle crossing an unresolved interface.
    for _ in range(24):
        triangles = shapely.delaunay_triangles(shapely.multipoints(points))
        corners = shapely.get_coordinates(triangles).reshape(-1, 4, 2)[:, :3]
        lookup = {tuple(point): index for index, point in enumerate(points)}
        cells = numpy.array([lookup[tuple(point)] for point in corners.reshape(-1, 2)]).reshape(-1, 3)
        neighbors = numpy.roll(cells, 1, axis=1)
        keys = numpy.minimum(cells, neighbors) * len(points) + numpy.maximum(cells, neighbors)
        present = numpy.isin(edges.min(axis=1) * len(points) + edges.max(axis=1), keys)
        if present.all():
            break
        first, last = edges[~present].T
        midpoints = (points[first] + points[last]) / 2
        middle = numpy.arange(len(points), len(points) + len(first))
        points = numpy.vstack((points, midpoints))
        edges = numpy.vstack((edges[present], numpy.column_stack((first, middle)), numpy.column_stack((middle, last))))
    else:
        raise ValueError("Unable to resolve touching material boundaries. Check the bundle geometry.")

    centres = points[cells].mean(axis=1)
    indices = numpy.full(len(cells), regions[0].index, dtype=float)
    for polygon, region in zip(polygons, regions[1:], strict=True):
        indices[shapely.contains_xy(polygon, *centres.T)] = region.index
    space = OptiFEM.FunctionSpace(points=points * width, cells=cells)
    if maximum is not None:
        for _ in range(32):
            corners = space.points[space.cells]
            lengths = numpy.linalg.norm(corners - numpy.roll(corners, 1, axis=1), axis=2)
            marked = lengths.max(axis=1) > maximum.m_as("meter") * (1 + 1e-10)
            if not marked.any():
                break
            space = space.refine(marked=marked)
            indices = indices[space.parent_cells]
        else:
            raise RuntimeError("Could not satisfy maximum_element_size.")
    return FittedSection(coordinate_system=axes, mesh=samples, element_index=indices), space
