# -*- coding: utf-8 -*-
"""Pure-Python conforming 2:1 transition-mesh generators.

The module has no Abaqus imports and stays compatible with the Python 2.7
interpreter shipped with Abaqus/CAE 2022.  Besides the robust mixed-element
fallback it provides mapped all-quad transition macros and swept all-hex
meshes.  The regular strategy keeps untouched coarse/fine blocks structured
and confines extraordinary vertices to a one-cell transition band.
"""
from __future__ import division

import itertools
import math


SIDES = ('LEFT', 'RIGHT', 'BOTTOM', 'TOP')
FACES_3D = ('XMIN', 'XMAX', 'YMIN', 'YMAX', 'ZMIN', 'ZMAX')


class TransitionMeshError(ValueError):
    """Raised when the requested transition topology is not valid."""


class MeshData(object):
    """Small transport object used between the topology and Abaqus layers."""

    def __init__(self, nodes, elements, boundary_nodes, logical_by_label,
                 metadata=None, element_sets=None):
        self.nodes = nodes
        self.elements = elements
        self.boundary_nodes = boundary_nodes
        self.logical_by_label = logical_by_label
        self.metadata = metadata or {}
        self.element_sets = element_sets or {}

    def count_shape(self, shape):
        return sum(1 for item in self.elements if item[1] == shape)


def _as_positive_int(value, name):
    try:
        ivalue = int(value)
    except (TypeError, ValueError):
        raise TransitionMeshError('%s must be an integer.' % name)
    if ivalue != value or ivalue <= 0:
        raise TransitionMeshError('%s must be a positive integer.' % name)
    return ivalue


def _as_nonnegative_int(value, name):
    try:
        ivalue = int(value)
    except (TypeError, ValueError):
        raise TransitionMeshError('%s must be an integer.' % name)
    if ivalue != value or ivalue < 0:
        raise TransitionMeshError('%s must be a non-negative integer.' % name)
    return ivalue


def _distance(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in range(3)))


def _vadd(a, b):
    return tuple(a[k] + b[k] for k in range(3))


def _vsub(a, b):
    return tuple(a[k] - b[k] for k in range(3))


def _vscale(value, vector):
    return tuple(value * vector[k] for k in range(3))


def _dot(a, b):
    return sum(a[k] * b[k] for k in range(3))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _norm(a):
    return math.sqrt(_dot(a, a))


def _coincident(a, b, tol):
    scale = max(1.0, _distance((0.0, 0.0, 0.0), a),
                _distance((0.0, 0.0, 0.0), b))
    return _distance(a, b) <= tol * scale


def _signed_tet_volume6(points):
    a, b, c, d = points
    return _dot(_vsub(b, a), _cross(_vsub(c, a), _vsub(d, a)))


def _make_logical_topology(nx, ny, fine_bounds):
    """Return the 2-D half-cell lattice and trapezoidal transition template."""
    i0, i1, j0, j1 = fine_bounds
    fine = set((i, j) for j in range(j0, j1) for i in range(i0, i1))
    logical_to_label = {}
    logical_by_label = {}
    elements = []
    roles = {
        'FINE_QUADS': [],
        'COARSE_QUADS': [],
        'TRANSITION_TRAPEZOIDS': [],
        'TRANSITION_TRIANGLES': [],
        'CORNER_TRANSITION_TRIANGLES': [],
    }

    def node_label(point):
        if point not in logical_to_label:
            label = len(logical_to_label) + 1
            logical_to_label[point] = label
            logical_by_label[label] = point
        return logical_to_label[point]

    def add_element(shape, logical_points, role):
        connectivity = tuple(node_label(point) for point in logical_points)
        label = len(elements) + 1
        elements.append((label, shape, connectivity))
        roles[role].append(label)

    for j in range(ny):
        for i in range(nx):
            x0 = 2 * i
            y0 = 2 * j
            bl = (x0, y0)
            br = (x0 + 2, y0)
            tr = (x0 + 2, y0 + 2)
            tl = (x0, y0 + 2)
            centre = (x0 + 1, y0 + 1)
            if (i, j) in fine:
                add_element('QUAD4', (bl, (x0 + 1, y0), centre,
                                      (x0, y0 + 1)), 'FINE_QUADS')
                add_element('QUAD4', ((x0 + 1, y0), br,
                                      (x0 + 2, y0 + 1), centre),
                            'FINE_QUADS')
                add_element('QUAD4', (centre, (x0 + 2, y0 + 1), tr,
                                      (x0 + 1, y0 + 2)), 'FINE_QUADS')
                add_element('QUAD4', ((x0, y0 + 1), centre,
                                      (x0 + 1, y0 + 2), tl),
                            'FINE_QUADS')
                continue

            split = {
                'BOTTOM': (i, j - 1) in fine,
                'RIGHT': (i + 1, j) in fine,
                'TOP': (i, j + 1) in fine,
                'LEFT': (i - 1, j) in fine,
            }
            split_sides = [side for side in SIDES if split[side]]
            if not split_sides:
                add_element('QUAD4', (bl, br, tr, tl), 'COARSE_QUADS')
                continue

            # A standard QUAD4 cannot place a midpoint on only one edge.  A
            # conforming one-side cell is therefore filled by two visibly
            # trapezoidal QUAD4 cells and one closing TRI3.
            if len(split_sides) == 1:
                side = split_sides[0]
                if side == 'LEFT':
                    mid = (x0, y0 + 1)
                    quads = ((bl, br, centre, mid),
                             (mid, centre, tr, tl))
                    triangle = (br, tr, centre)
                elif side == 'RIGHT':
                    mid = (x0 + 2, y0 + 1)
                    quads = ((bl, br, mid, centre),
                             (centre, mid, tr, tl))
                    triangle = (bl, centre, tl)
                elif side == 'BOTTOM':
                    mid = (x0 + 1, y0)
                    quads = ((bl, mid, centre, tl),
                             (mid, br, tr, centre))
                    triangle = (tl, centre, tr)
                else:
                    mid = (x0 + 1, y0 + 2)
                    quads = ((bl, centre, mid, tl),
                             (centre, br, tr, mid))
                    triangle = (bl, br, centre)
                for quad in quads:
                    add_element('QUAD4', quad, 'TRANSITION_TRAPEZOIDS')
                add_element('TRI3', triangle, 'TRANSITION_TRIANGLES')
                continue

            polygon = [bl]
            if split['BOTTOM']:
                polygon.append((x0 + 1, y0))
            polygon.append(br)
            if split['RIGHT']:
                polygon.append((x0 + 2, y0 + 1))
            polygon.append(tr)
            if split['TOP']:
                polygon.append((x0 + 1, y0 + 2))
            polygon.append(tl)
            if split['LEFT']:
                polygon.append((x0, y0 + 1))
            for index in range(len(polygon)):
                add_element('TRI3',
                            (centre, polygon[index],
                             polygon[(index + 1) % len(polygon)]),
                            'CORNER_TRANSITION_TRIANGLES')

    boundary = {'LEFT': [], 'RIGHT': [], 'BOTTOM': [], 'TOP': []}
    for logical, label in logical_to_label.items():
        ii, jj = logical
        if ii == 0:
            boundary['LEFT'].append((jj, label))
        if ii == 2 * nx:
            boundary['RIGHT'].append((jj, label))
        if jj == 0:
            boundary['BOTTOM'].append((ii, label))
        if jj == 2 * ny:
            boundary['TOP'].append((ii, label))
    for side in SIDES:
        boundary[side] = tuple(label for _, label in sorted(boundary[side]))
    clean_roles = dict((name, tuple(labels)) for name, labels in roles.items()
                       if labels)
    return (logical_to_label, logical_by_label, elements, boundary,
            clean_roles)


def _mesh_from_mapper(nx, ny, fine_bounds, mapper, metadata=None):
    result = _make_logical_topology(nx, ny, fine_bounds)
    logical_to_label, logical_by_label, elements, boundary, roles = result
    nodes = []
    for logical, label in sorted(logical_to_label.items(),
                                 key=lambda item: item[1]):
        u = logical[0] / float(2 * nx)
        v = logical[1] / float(2 * ny)
        point = tuple(float(value) for value in mapper(u, v))
        if len(point) != 3:
            raise TransitionMeshError('The coordinate mapper must return 3 values.')
        nodes.append((label, point))
    data = MeshData(nodes, elements, boundary, logical_by_label, metadata,
                    roles)
    validate_topology(data)
    return data


def create_plate_mesh(width, height, nx, ny, transition_sides,
                      offsets=None, origin=(0.0, 0.0, 0.0)):
    """Create a rectangular shell/2-D mesh with two or three 2:1 sides."""
    width = float(width)
    height = float(height)
    if width <= 0.0 or height <= 0.0:
        raise TransitionMeshError('Plate width and height must be positive.')
    nx = _as_positive_int(nx, 'nx')
    ny = _as_positive_int(ny, 'ny')
    if len(origin) != 3:
        raise TransitionMeshError('origin must have three coordinates.')
    origin = tuple(float(value) for value in origin)
    sides = tuple(str(side).upper() for side in transition_sides)
    if len(sides) not in (2, 3):
        raise TransitionMeshError('Select exactly two or three transition sides.')
    if len(set(sides)) != len(sides):
        raise TransitionMeshError('Transition sides must be different.')
    for side in sides:
        if side not in SIDES:
            raise TransitionMeshError('Unknown transition side: %s' % side)
    raw_offsets = offsets or {}
    side_offsets = {}
    for side in SIDES:
        side_offsets[side] = _as_nonnegative_int(
            raw_offsets.get(side, 0), side + ' offset')
    for side in sides:
        if side_offsets[side] < 1:
            raise TransitionMeshError(
                '%s offset must be at least one coarse cell.' % side)
    i0 = side_offsets['LEFT'] if 'LEFT' in sides else 0
    i1 = nx - side_offsets['RIGHT'] if 'RIGHT' in sides else nx
    j0 = side_offsets['BOTTOM'] if 'BOTTOM' in sides else 0
    j1 = ny - side_offsets['TOP'] if 'TOP' in sides else ny
    if not (0 <= i0 < i1 <= nx and 0 <= j0 < j1 <= ny):
        raise TransitionMeshError(
            'The side offsets leave no fine region; reduce offsets or increase nx/ny.')
    ox, oy, oz = origin

    def mapper(u, v):
        return (ox + width * u, oy + height * v, oz)

    metadata = {
        'dimension': '2D', 'mode': '%d_SIDE' % len(sides),
        'transition_sides': sides, 'offsets': side_offsets,
        'fine_bounds': (i0, i1, j0, j1),
        'coarse_divisions': (nx, ny), 'ratio': '2:1',
        'transition_template': 'TWO_TRAPEZOIDS_PLUS_TRIANGLE',
    }
    return _mesh_from_mapper(nx, ny, (i0, i1, j0, j1), mapper, metadata)


def _signed_logical_quad_area(points):
    return 0.5 * sum(
        points[index][0] * points[(index + 1) % 4][1] -
        points[(index + 1) % 4][0] * points[index][1]
        for index in range(4))


def _regular_quad_topology(nx, ny, fine_bounds, transition_sides):
    """Create a mapped all-QUAD4 topology with repeatable 2:1 macros.

    The elementary density-change macro covers two coarse cells along the
    interface.  Its fine edge has four segments, its coarse edge two, and
    three internal nodes organize six QUAD4 cells.  This even-period template
    is the smallest useful regular pattern that does not put a midpoint on a
    single unsplit QUAD4 edge.
    """
    i0, i1, j0, j1 = fine_bounds
    sides = tuple(str(side).upper() for side in transition_sides)
    for side in sides:
        if side not in SIDES:
            raise TransitionMeshError('Unknown transition side: %s' % side)
    tangential = {
        'LEFT': j1 - j0, 'RIGHT': j1 - j0,
        'BOTTOM': i1 - i0, 'TOP': i1 - i0,
    }
    for side in sides:
        if tangential[side] % 2:
            raise TransitionMeshError(
                '%s regular all-quad transition needs an even fine-region '
                'span; current span is %d coarse cells.' %
                (side, tangential[side]))

    logical_to_label = {}
    logical_by_label = {}
    elements = []
    roles = {
        'FINE_QUADS': [], 'COARSE_QUADS': [],
        'TRANSITION_QUADS': [], 'REGULAR_TEMPLATE_QUADS': [],
        'ALL_QUADS': [],
    }

    def node_label(point):
        point = (float(point[0]), float(point[1]))
        if point not in logical_to_label:
            label = len(logical_to_label) + 1
            logical_to_label[point] = label
            logical_by_label[label] = point
        return logical_to_label[point]

    def add_quad(points, role):
        points = tuple((float(p[0]), float(p[1])) for p in points)
        if _signed_logical_quad_area(points) < 0.0:
            points = tuple(reversed(points))
        if _signed_logical_quad_area(points) <= 1.0e-14:
            raise TransitionMeshError('A regular transition quad is degenerate.')
        label = len(elements) + 1
        elements.append((label, 'QUAD4',
                         tuple(node_label(point) for point in points)))
        roles[role].append(label)
        roles['ALL_QUADS'].append(label)
        if role == 'TRANSITION_QUADS':
            roles['REGULAR_TEMPLATE_QUADS'].append(label)

    # Unit macro: fine edge s=0 with four half-size intervals, coarse edge
    # s=2 with two full-size intervals.  The three inner nodes are aligned,
    # avoiding the face-centre fans used by the previous conversion strategy.
    macro_nodes = (
        (0, 0), (2, 0), (2, 2), (2, 4), (0, 4),
        (0, 3), (0, 2), (0, 1), (1, 1), (1, 2), (1, 3),
    )
    macro_quads = (
        (0, 1, 8, 7), (2, 9, 8, 1), (4, 5, 10, 3),
        (2, 3, 10, 9), (6, 7, 8, 9), (5, 6, 9, 10),
    )

    transition_cells = set()

    def add_macro(side, base):
        mapped = []
        for s, t in macro_nodes:
            if side == 'LEFT':
                point = (2 * i0 - s, base + t)
            elif side == 'RIGHT':
                point = (2 * i1 + s, base + t)
            elif side == 'BOTTOM':
                point = (base + t, 2 * j0 - s)
            else:
                point = (base + t, 2 * j1 + s)
            mapped.append(point)
        for connectivity in macro_quads:
            add_quad(tuple(mapped[index] for index in connectivity),
                     'TRANSITION_QUADS')

    if 'LEFT' in sides:
        for j in range(j0, j1, 2):
            add_macro('LEFT', 2 * j)
            transition_cells.update(((i0 - 1, j), (i0 - 1, j + 1)))
    if 'RIGHT' in sides:
        for j in range(j0, j1, 2):
            add_macro('RIGHT', 2 * j)
            transition_cells.update(((i1, j), (i1, j + 1)))
    if 'BOTTOM' in sides:
        for i in range(i0, i1, 2):
            add_macro('BOTTOM', 2 * i)
            transition_cells.update(((i, j0 - 1), (i + 1, j0 - 1)))
    if 'TOP' in sides:
        for i in range(i0, i1, 2):
            add_macro('TOP', 2 * i)
            transition_cells.update(((i, j1), (i + 1, j1)))

    for j in range(ny):
        for i in range(nx):
            if (i, j) in transition_cells:
                continue
            x0, y0 = 2 * i, 2 * j
            if i0 <= i < i1 and j0 <= j < j1:
                for di, dj in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    xx = x0 + di
                    yy = y0 + dj
                    add_quad(((xx, yy), (xx + 1, yy),
                              (xx + 1, yy + 1), (xx, yy + 1)),
                             'FINE_QUADS')
            else:
                add_quad(((x0, y0), (x0 + 2, y0),
                          (x0 + 2, y0 + 2), (x0, y0 + 2)),
                         'COARSE_QUADS')

    boundary = dict((side, []) for side in SIDES)
    for logical, label in logical_to_label.items():
        x, y = logical
        if abs(x) <= 1.0e-12:
            boundary['LEFT'].append((y, label))
        if abs(x - 2 * nx) <= 1.0e-12:
            boundary['RIGHT'].append((y, label))
        if abs(y) <= 1.0e-12:
            boundary['BOTTOM'].append((x, label))
        if abs(y - 2 * ny) <= 1.0e-12:
            boundary['TOP'].append((x, label))
    for side in SIDES:
        boundary[side] = tuple(label for _, label in sorted(boundary[side]))
    clean_roles = dict((name, tuple(labels)) for name, labels in roles.items()
                       if labels)
    return logical_to_label, logical_by_label, elements, boundary, clean_roles


def _regular_mesh_from_mapper(nx, ny, fine_bounds, transition_sides,
                              mapper, metadata=None):
    result = _regular_quad_topology(nx, ny, fine_bounds, transition_sides)
    _, logical_by_label, elements, boundary, roles = result
    nodes = []
    for label, logical in sorted(logical_by_label.items()):
        u = logical[0] / float(2 * nx)
        v = logical[1] / float(2 * ny)
        point = tuple(float(value) for value in mapper(u, v))
        if len(point) != 3:
            raise TransitionMeshError('The coordinate mapper must return 3 values.')
        nodes.append((label, point))
    data = MeshData(nodes, elements, boundary, logical_by_label,
                    metadata or {}, roles)
    validate_topology(data)
    return data


def create_regular_plate_mesh(width, height, nx, ny, transition_sides,
                              offsets=None, origin=(0.0, 0.0, 0.0),
                              min_scaled_jacobian=0.25,
                              max_aspect_ratio=5.0):
    """Create a HyperMesh-style mapped all-quad 2:1 transition plate."""
    width, height = float(width), float(height)
    if width <= 0.0 or height <= 0.0:
        raise TransitionMeshError('Plate width and height must be positive.')
    nx = _as_positive_int(nx, 'nx')
    ny = _as_positive_int(ny, 'ny')
    sides = tuple(str(side).upper() for side in transition_sides)
    if not 1 <= len(sides) <= 4 or len(set(sides)) != len(sides):
        raise TransitionMeshError('Select one to four different transition sides.')
    raw_offsets = offsets or {}
    side_offsets = dict((side, _as_nonnegative_int(
        raw_offsets.get(side, 0), side + ' offset')) for side in SIDES)
    for side in sides:
        if side_offsets[side] < 1:
            raise TransitionMeshError(
                '%s offset must be at least one coarse cell.' % side)
    i0 = side_offsets['LEFT'] if 'LEFT' in sides else 0
    i1 = nx - side_offsets['RIGHT'] if 'RIGHT' in sides else nx
    j0 = side_offsets['BOTTOM'] if 'BOTTOM' in sides else 0
    j1 = ny - side_offsets['TOP'] if 'TOP' in sides else ny
    if not (0 <= i0 < i1 <= nx and 0 <= j0 < j1 <= ny):
        raise TransitionMeshError(
            'The side offsets leave no fine region; reduce offsets or increase divisions.')
    ox, oy, oz = tuple(float(value) for value in origin)

    def mapper(u, v):
        return ox + width * u, oy + height * v, oz

    metadata = {
        'dimension': '2D', 'mode': '%d_SIDE' % len(sides),
        'transition_sides': sides, 'offsets': side_offsets,
        'fine_bounds': (i0, i1, j0, j1),
        'coarse_divisions': (nx, ny), 'ratio': '2:1',
        'element_topology': 'ALL_QUAD4',
        'mesh_strategy': 'REGULAR_MAPPED_TEMPLATE',
        'transition_template': 'EVEN_PAIR_6_QUAD',
    }
    data = _regular_mesh_from_mapper(
        nx, ny, (i0, i1, j0, j1), sides, mapper, metadata)
    enforce_quality(data, min_scaled_jacobian, max_aspect_ratio)
    return data


def _point_on_boundary(points, parameter):
    count = len(points) - 1
    scaled = max(0.0, min(1.0, parameter)) * count
    index = min(int(math.floor(scaled + 1.0e-12)), count - 1)
    fraction = scaled - index
    if parameter >= 1.0:
        return tuple(points[-1])
    return _vadd(_vscale(1.0 - fraction, points[index]),
                 _vscale(fraction, points[index + 1]))


def create_matching_face_mesh(bottom, right, top, left,
                              fine_i0, fine_i1, fine_j0, fine_j1,
                              tolerance=1.0e-8):
    """Create a patch whose four boundaries exactly copy supplied chains."""
    curves = []
    for name, values in (('bottom', bottom), ('right', right),
                         ('top', top), ('left', left)):
        curve = [tuple(float(x) for x in point) for point in values]
        if len(curve) < 2:
            raise TransitionMeshError('%s needs at least two nodes.' % name)
        if any(len(point) != 3 for point in curve):
            raise TransitionMeshError('%s node coordinates must be 3-D.' % name)
        curves.append(curve)
    bottom, right, top, left = curves
    nx = len(bottom) - 1
    ny = len(left) - 1
    if len(top) - 1 != nx:
        raise TransitionMeshError(
            'Opposite horizontal edges must have the same segment count.')
    if len(right) - 1 != ny:
        raise TransitionMeshError(
            'Opposite vertical edges must have the same segment count.')
    corner_pairs = ((bottom[0], left[0]), (bottom[-1], right[0]),
                    (top[0], left[-1]), (top[-1], right[-1]))
    for first, second in corner_pairs:
        if not _coincident(first, second, tolerance):
            raise TransitionMeshError(
                'Boundary chains do not meet at a common corner.')
    i0 = _as_nonnegative_int(fine_i0, 'fine_i0')
    i1 = _as_nonnegative_int(fine_i1, 'fine_i1')
    j0 = _as_nonnegative_int(fine_j0, 'fine_j0')
    j1 = _as_nonnegative_int(fine_j1, 'fine_j1')
    if not (1 <= i0 < i1 <= nx - 1 and
            1 <= j0 < j1 <= ny - 1):
        raise TransitionMeshError(
            'The local fine box must be at least one coarse cell away from every boundary.')
    c00, c10, c01, c11 = bottom[0], bottom[-1], top[0], top[-1]

    def mapper(u, v):
        bu = _point_on_boundary(bottom, u)
        tu = _point_on_boundary(top, u)
        lv = _point_on_boundary(left, v)
        rv = _point_on_boundary(right, v)
        boundary_sum = _vadd(
            _vadd(_vscale(1.0 - v, bu), _vscale(v, tu)),
            _vadd(_vscale(1.0 - u, lv), _vscale(u, rv)))
        bilinear = _vadd(
            _vadd(_vscale((1.0 - u) * (1.0 - v), c00),
                  _vscale(u * (1.0 - v), c10)),
            _vadd(_vscale((1.0 - u) * v, c01),
                  _vscale(u * v, c11)))
        return _vsub(boundary_sum, bilinear)

    metadata = {
        'dimension': '2D', 'mode': 'MATCH_FACE',
        'fine_bounds': (i0, i1, j0, j1),
        'coarse_divisions': (nx, ny), 'ratio': '2:1',
        'transition_template': 'TWO_TRAPEZOIDS_PLUS_TRIANGLE',
    }
    result = _mesh_from_mapper(nx, ny, (i0, i1, j0, j1), mapper,
                               metadata)
    label_to_point = dict(result.nodes)
    expected = {'BOTTOM': bottom, 'RIGHT': right,
                'TOP': top, 'LEFT': left}
    for side in SIDES:
        actual = [label_to_point[label]
                  for label in result.boundary_nodes[side]]
        if len(actual) != len(expected[side]):
            raise TransitionMeshError(
                '%s boundary gained nodes and no longer matches.' % side)
        for actual_point, expected_point in zip(actual, expected[side]):
            if not _coincident(actual_point, expected_point, tolerance):
                raise TransitionMeshError(
                    '%s boundary coordinate mismatch.' % side)
    return result


def create_regular_matching_face_mesh(bottom, right, top, left,
                                      fine_i0, fine_i1,
                                      fine_j0, fine_j1,
                                      tolerance=1.0e-8,
                                      min_scaled_jacobian=0.20,
                                      max_aspect_ratio=8.0):
    """Map the regular six-quad transition macro to a four-sided patch.

    The supplied boundary chains are copied exactly.  No new boundary node is
    introduced, so the rebuilt orphan-mesh patch shares its complete interface
    with the untouched surrounding QUAD4 mesh.
    """
    curves = []
    for name, values in (('bottom', bottom), ('right', right),
                         ('top', top), ('left', left)):
        curve = [tuple(float(x) for x in point) for point in values]
        if len(curve) < 2 or any(len(point) != 3 for point in curve):
            raise TransitionMeshError(
                '%s needs at least two three-dimensional nodes.' % name)
        curves.append(curve)
    bottom, right, top, left = curves
    nx, ny = len(bottom) - 1, len(left) - 1
    if len(top) - 1 != nx or len(right) - 1 != ny:
        raise TransitionMeshError(
            'Opposite patch sides must have equal segment counts.')
    corner_pairs = ((bottom[0], left[0]), (bottom[-1], right[0]),
                    (top[0], left[-1]), (top[-1], right[-1]))
    if any(not _coincident(a, b, tolerance) for a, b in corner_pairs):
        raise TransitionMeshError('Boundary chains do not meet at common corners.')
    i0 = _as_nonnegative_int(fine_i0, 'fine_i0')
    i1 = _as_nonnegative_int(fine_i1, 'fine_i1')
    j0 = _as_nonnegative_int(fine_j0, 'fine_j0')
    j1 = _as_nonnegative_int(fine_j1, 'fine_j1')
    if not (1 <= i0 < i1 <= nx - 1 and
            1 <= j0 < j1 <= ny - 1):
        raise TransitionMeshError(
            'The regular fine box must be at least one coarse cell from every boundary.')
    c00, c10, c01, c11 = bottom[0], bottom[-1], top[0], top[-1]

    def mapper(u, v):
        bu = _point_on_boundary(bottom, u)
        tu = _point_on_boundary(top, u)
        lv = _point_on_boundary(left, v)
        rv = _point_on_boundary(right, v)
        boundary_sum = _vadd(
            _vadd(_vscale(1.0 - v, bu), _vscale(v, tu)),
            _vadd(_vscale(1.0 - u, lv), _vscale(u, rv)))
        bilinear = _vadd(
            _vadd(_vscale((1.0 - u) * (1.0 - v), c00),
                  _vscale(u * (1.0 - v), c10)),
            _vadd(_vscale((1.0 - u) * v, c01),
                  _vscale(u * v, c11)))
        return _vsub(boundary_sum, bilinear)

    metadata = {
        'dimension': '2D', 'mode': 'MATCH_FACE_REGULAR_ALL_QUAD4',
        'fine_bounds': (i0, i1, j0, j1),
        'coarse_divisions': (nx, ny), 'ratio': '2:1',
        'element_topology': 'ALL_QUAD4',
        'mesh_strategy': 'REGULAR_MAPPED_TEMPLATE',
        'transition_template': 'EVEN_PAIR_6_QUAD',
    }
    result = _regular_mesh_from_mapper(
        nx, ny, (i0, i1, j0, j1), SIDES, mapper, metadata)
    label_to_point = dict(result.nodes)
    expected = {'BOTTOM': bottom, 'RIGHT': right,
                'TOP': top, 'LEFT': left}
    for side in SIDES:
        actual = [label_to_point[label]
                  for label in result.boundary_nodes[side]]
        if len(actual) != len(expected[side]):
            raise TransitionMeshError(
                '%s boundary gained nodes and no longer matches.' % side)
        for actual_point, expected_point in zip(actual, expected[side]):
            if not _coincident(actual_point, expected_point, tolerance):
                raise TransitionMeshError('%s boundary coordinate mismatch.' % side)
    enforce_quality(result, min_scaled_jacobian, max_aspect_ratio)
    return result


def extract_four_sided_patch_boundary(element_connectivities,
                                      node_coordinates,
                                      straight_tolerance=1.0e-7):
    """Order the boundary of a connected, planar four-sided QUAD4 patch."""
    if not element_connectivities:
        raise TransitionMeshError('Select at least one quadrilateral element.')
    edge_use = {}
    for connectivity in element_connectivities:
        if len(connectivity) != 4 or len(set(connectivity)) != 4:
            raise TransitionMeshError(
                '2-D local mode accepts linear quadrilateral elements only.')
        for index in range(4):
            edge = tuple(sorted((connectivity[index],
                                 connectivity[(index + 1) % 4])))
            edge_use[edge] = edge_use.get(edge, 0) + 1
    if any(value > 2 for value in edge_use.values()):
        raise TransitionMeshError('The selected patch is non-manifold.')
    boundary_edges = [edge for edge, count in edge_use.items() if count == 1]
    adjacency = {}
    for a, b in boundary_edges:
        adjacency.setdefault(a, []).append(b)
        adjacency.setdefault(b, []).append(a)
    if not adjacency or any(len(values) != 2 for values in adjacency.values()):
        raise TransitionMeshError(
            'Selected elements must form one patch without holes or branches.')
    start = min(adjacency.keys())
    cycle = [start]
    previous = None
    current = start
    for _ in range(len(adjacency) - 1):
        candidates = [value for value in adjacency[current]
                      if value != previous]
        if not candidates:
            raise TransitionMeshError('Could not order the selected boundary.')
        nxt = min(candidates) if previous is None else candidates[0]
        if nxt == start:
            raise TransitionMeshError('The selected boundary closes too early.')
        cycle.append(nxt)
        previous, current = current, nxt
    if start not in adjacency[current]:
        raise TransitionMeshError('The selected boundary is not a closed loop.')
    if any(label not in node_coordinates for label in cycle):
        raise TransitionMeshError('A selected element refers to a missing node.')
    points = [node_coordinates[label] for label in cycle]
    normal = None
    for index in range(1, len(points) - 1):
        candidate = _cross(_vsub(points[index], points[0]),
                           _vsub(points[index + 1], points[0]))
        if _norm(candidate) > straight_tolerance:
            normal = candidate
            break
    if normal is None:
        raise TransitionMeshError('The selected patch boundary is degenerate.')
    normal_length = _norm(normal)
    scale = max(1.0, max(_distance(points[0], point) for point in points))
    for point in points:
        distance = abs(_dot(_vsub(point, points[0]), normal)) / normal_length
        if distance > straight_tolerance * scale:
            raise TransitionMeshError('The selected 2-D patch must be planar.')
    corners = []
    count = len(cycle)
    for index in range(count):
        previous_point = points[(index - 1) % count]
        point = points[index]
        next_point = points[(index + 1) % count]
        a = _vsub(point, previous_point)
        b = _vsub(next_point, point)
        denominator = _norm(a) * _norm(b)
        if denominator <= straight_tolerance:
            raise TransitionMeshError('The selected boundary has a zero edge.')
        sine = _norm(_cross(a, b)) / denominator
        cosine = _dot(a, b) / denominator
        if sine > straight_tolerance and cosine < 1.0 - straight_tolerance:
            corners.append(index)
    if len(corners) != 4:
        raise TransitionMeshError(
            'The selected patch must have four straight sides; found %d corners.'
            % len(corners))
    first = min(range(4), key=lambda value: cycle[corners[value]])
    corners = corners[first:] + corners[:first]
    chains = []
    for side in range(4):
        begin = corners[side]
        end = corners[(side + 1) % 4]
        chain = [cycle[begin]]
        index = begin
        while index != end:
            index = (index + 1) % count
            chain.append(cycle[index])
        chains.append(tuple(chain))
    if len(chains[0]) != len(chains[2]) or \
            len(chains[1]) != len(chains[3]):
        raise TransitionMeshError(
            'Opposite patch sides must have equal segment counts.')
    return tuple(chains)


def _tet_edges(connectivity):
    return tuple(tuple(sorted(edge)) for edge in
                 itertools.combinations(connectivity, 2))


def _orient_tet(connectivity, coordinates):
    volume6 = _signed_tet_volume6([coordinates[label]
                                   for label in connectivity])
    if abs(volume6) <= 1.0e-14:
        raise TransitionMeshError('A zero-volume tetrahedron was generated.')
    if volume6 < 0.0:
        connectivity = (connectivity[1], connectivity[0],
                        connectivity[2], connectivity[3])
    return tuple(connectivity)


def _bisect_tetrahedra(coordinates, tetrahedra, marked_edges):
    """Conformingly bisect each marked edge in all incident tetrahedra."""
    next_node = max(coordinates.keys()) + 1 if coordinates else 1
    midpoint_by_edge = {}
    current = list(tetrahedra)
    split_sources = set()
    for edge in sorted(marked_edges):
        a, b = edge
        if not any(a in item[0] and b in item[0] for item in current):
            continue
        if edge not in midpoint_by_edge:
            midpoint = tuple(0.5 * (coordinates[a][axis] +
                                    coordinates[b][axis])
                             for axis in range(3))
            midpoint_by_edge[edge] = next_node
            coordinates[next_node] = midpoint
            next_node += 1
        mid = midpoint_by_edge[edge]
        replacements = []
        for connectivity, source in current:
            if a in connectivity and b in connectivity:
                others = [label for label in connectivity
                          if label not in (a, b)]
                replacements.append((
                    _orient_tet((a, mid, others[0], others[1]), coordinates),
                    source))
                replacements.append((
                    _orient_tet((mid, b, others[0], others[1]), coordinates),
                    source))
                split_sources.add(source)
            else:
                replacements.append((connectivity, source))
        current = replacements
    return coordinates, current, midpoint_by_edge, split_sources


def _axis_from_face(face):
    return face[0]


def _choose_sweep_axis(faces, requested):
    requested = str(requested or 'AUTO').upper()
    if requested in ('X', 'Y', 'Z'):
        return requested
    if requested != 'AUTO':
        raise TransitionMeshError('Sweep axis must be AUTO, X, Y, or Z.')
    used = set(_axis_from_face(face) for face in faces)
    # Keep every density transition in the mapped source face whenever one
    # coordinate axis is unused.  For a true XYZ request, Z is the stable
    # default and its 2:1 change is represented by paired sweep-layer heights.
    for axis in ('Z', 'Y', 'X'):
        if axis not in used:
            return axis
    return 'Z'


def _layer_coordinates(count, lower, upper):
    values = []
    for index in range(count):
        start = 2.0 * index
        if index == 0:
            values.append(start)
        if lower <= index < upper:
            values.append(start + 1.0)
        values.append(start + 2.0)
    # Avoid duplicate values when count is zero (guarded by callers) and make
    # the output deterministic in Python 2 and 3.
    result = []
    for value in values:
        if not result or abs(value - result[-1]) > 1.0e-12:
            result.append(value)
    return tuple(result)


def create_regular_solid_mesh(width, height, depth, nx, ny, nz,
                              transition_faces, offsets=None,
                              origin=(0.0, 0.0, 0.0), sweep_axis='AUTO',
                              min_scaled_jacobian=0.20,
                              max_aspect_ratio=8.0):
    """Create a regular mapped/swept all-HEX8 2:1 transition solid.

    Density changes normal to the mapped source-face edges use the six-quad
    template.  When all X/Y/Z directions are requested, the selected sweep
    direction uses an abrupt paired-layer 2:1 height step while the mapped
    topology is held constant.  This mirrors the mappable-source/target solid
    workflow and deliberately avoids tetrahedral barycentric conversion.
    """
    dimensions = {'X': float(width), 'Y': float(height), 'Z': float(depth)}
    divisions = {'X': _as_positive_int(nx, 'nx'),
                 'Y': _as_positive_int(ny, 'ny'),
                 'Z': _as_positive_int(nz, 'nz')}
    if any(value <= 0.0 for value in dimensions.values()):
        raise TransitionMeshError('Solid dimensions must be positive.')
    if len(origin) != 3:
        raise TransitionMeshError('origin must have three coordinates.')
    origin = tuple(float(value) for value in origin)
    faces = tuple(str(face).upper() for face in transition_faces)
    if not 1 <= len(faces) <= 6 or len(set(faces)) != len(faces):
        raise TransitionMeshError(
            'Select one to six different regular transition faces.')
    for face in faces:
        if face not in FACES_3D:
            raise TransitionMeshError('Unknown transition face: %s' % face)
    raw_offsets = offsets or {}
    face_offsets = dict((face, _as_nonnegative_int(
        raw_offsets.get(face, 0), face + ' offset')) for face in FACES_3D)
    for face in faces:
        if face_offsets[face] < 1:
            raise TransitionMeshError(
                '%s offset must be at least one coarse cell.' % face)

    bounds = {}
    for axis in ('X', 'Y', 'Z'):
        low_face, high_face = axis + 'MIN', axis + 'MAX'
        low = face_offsets[low_face] if low_face in faces else 0
        high = divisions[axis] - (face_offsets[high_face]
                                  if high_face in faces else 0)
        if not 0 <= low < high <= divisions[axis]:
            raise TransitionMeshError(
                '%s offsets leave no fine volume.' % axis)
        bounds[axis] = (low, high)

    sweep = _choose_sweep_axis(faces, sweep_axis)
    cross_axes = tuple(axis for axis in ('X', 'Y', 'Z') if axis != sweep)
    a_axis, b_axis = cross_axes
    side_map = {
        a_axis + 'MIN': 'LEFT', a_axis + 'MAX': 'RIGHT',
        b_axis + 'MIN': 'BOTTOM', b_axis + 'MAX': 'TOP',
    }
    cross_sides = tuple(side_map[face] for face in faces if face in side_map)
    na, nb = divisions[a_axis], divisions[b_axis]
    a0, a1 = bounds[a_axis]
    b0, b1 = bounds[b_axis]

    def surface_mapper(u, v):
        # Logical coordinates are sufficient here; the extrusion mapper below
        # writes final physical X/Y/Z coordinates.
        return 2.0 * na * u, 2.0 * nb * v, 0.0

    surface_metadata = {
        'dimension': '2D', 'mode': 'SOLID_SOURCE_FACE',
        'fine_bounds': (a0, a1, b0, b1),
        'coarse_divisions': (na, nb), 'ratio': '2:1',
        'element_topology': 'ALL_QUAD4',
        'mesh_strategy': 'REGULAR_MAPPED_TEMPLATE',
    }
    surface = _regular_mesh_from_mapper(
        na, nb, (a0, a1, b0, b1), cross_sides,
        surface_mapper, surface_metadata)

    sweep_count = divisions[sweep]
    sweep_low, sweep_high = bounds[sweep]
    sweep_is_transitioned = (sweep + 'MIN' in faces or
                              sweep + 'MAX' in faces)
    if sweep_is_transitioned:
        layers = _layer_coordinates(sweep_count, sweep_low, sweep_high)
    else:
        layers = tuple(2.0 * index for index in range(sweep_count + 1))

    surface_nodes = dict(surface.nodes)
    surface_logical = dict(surface.logical_by_label)
    node_by_layer_surface = {}
    nodes = []
    logical_by_label = {}
    next_label = 1
    for layer_index, sweep_value in enumerate(layers):
        for surface_label in sorted(surface_nodes.keys()):
            a_value, b_value = surface_logical[surface_label]
            logical_values = {a_axis: a_value, b_axis: b_value,
                              sweep: sweep_value}
            physical_values = {}
            for axis, origin_value in zip(('X', 'Y', 'Z'), origin):
                physical_values[axis] = origin_value + dimensions[axis] * \
                    logical_values[axis] / (2.0 * divisions[axis])
            point = (physical_values['X'], physical_values['Y'],
                     physical_values['Z'])
            logical_point = (logical_values['X'], logical_values['Y'],
                             logical_values['Z'])
            node_by_layer_surface[(layer_index, surface_label)] = next_label
            nodes.append((next_label, point))
            logical_by_label[next_label] = logical_point
            next_label += 1

    roles = {'ALL_HEXES': [], 'REGULAR_SWEEP_HEXES': [],
             'FINE_SWEEP_LAYERS': [], 'COARSE_SWEEP_LAYERS': []}
    source_roles = _roles_by_element(surface.element_sets)
    for name in surface.element_sets:
        roles['SOURCE_' + name] = []
    elements = []
    for layer_index in range(len(layers) - 1):
        step = layers[layer_index + 1] - layers[layer_index]
        for source_label, _, quad in surface.elements:
            bottom = [node_by_layer_surface[(layer_index, label)]
                      for label in quad]
            top = [node_by_layer_surface[(layer_index + 1, label)]
                   for label in quad]
            if sweep == 'Y':
                bottom = [bottom[0], bottom[3], bottom[2], bottom[1]]
                top = [top[0], top[3], top[2], top[1]]
            connectivity = tuple(bottom + top)
            label = len(elements) + 1
            elements.append((label, 'HEX8', connectivity))
            roles['ALL_HEXES'].append(label)
            roles['REGULAR_SWEEP_HEXES'].append(label)
            if step < 1.5:
                roles['FINE_SWEEP_LAYERS'].append(label)
            else:
                roles['COARSE_SWEEP_LAYERS'].append(label)
            for source_role in source_roles.get(source_label, ()):
                roles['SOURCE_' + source_role].append(label)

    boundary = dict((face, []) for face in FACES_3D)
    maxima = dict((axis, 2.0 * divisions[axis])
                  for axis in ('X', 'Y', 'Z'))
    for label, logical in logical_by_label.items():
        values = dict(zip(('X', 'Y', 'Z'), logical))
        for axis in ('X', 'Y', 'Z'):
            if abs(values[axis]) <= 1.0e-12:
                boundary[axis + 'MIN'].append(label)
            if abs(values[axis] - maxima[axis]) <= 1.0e-12:
                boundary[axis + 'MAX'].append(label)
    for face in FACES_3D:
        boundary[face] = tuple(sorted(boundary[face]))
    metadata = {
        'dimension': '3D', 'mode': '3D_%d_FACE_REGULAR' % len(faces),
        'transition_faces': faces, 'offsets': face_offsets,
        'fine_bounds': (bounds['X'][0], bounds['X'][1],
                        bounds['Y'][0], bounds['Y'][1],
                        bounds['Z'][0], bounds['Z'][1]),
        'coarse_divisions': (divisions['X'], divisions['Y'],
                             divisions['Z']),
        'logical_box': (0.0, 2.0 * divisions['X'],
                        0.0, 2.0 * divisions['Y'],
                        0.0, 2.0 * divisions['Z']),
        'ratio': '2:1', 'element_topology': 'ALL_HEX8',
        'mesh_strategy': 'REGULAR_MAPPED_SWEEP',
        'transition_template': 'EVEN_PAIR_6_QUAD_SWEEP',
        'sweep_axis': sweep,
        'sweep_axis_strategy': ('PAIRED_LAYER_STEP'
                                if sweep_is_transitioned else 'UNIFORM'),
    }
    clean_roles = dict((name, tuple(labels)) for name, labels in roles.items()
                       if labels)
    data = MeshData(nodes, elements, boundary, logical_by_label,
                    metadata, clean_roles)
    validate_topology(data)
    enforce_quality(data, min_scaled_jacobian, max_aspect_ratio)
    return data


def create_solid_mesh(width, height, depth, nx, ny, nz,
                      transition_faces, offsets=None,
                      origin=(0.0, 0.0, 0.0)):
    """Create a conforming 3-D 2:1 tetra mesh in two or three directions."""
    width, height, depth = float(width), float(height), float(depth)
    if width <= 0.0 or height <= 0.0 or depth <= 0.0:
        raise TransitionMeshError('Solid dimensions must be positive.')
    nx = _as_positive_int(nx, 'nx')
    ny = _as_positive_int(ny, 'ny')
    nz = _as_positive_int(nz, 'nz')
    if len(origin) != 3:
        raise TransitionMeshError('origin must have three coordinates.')
    origin = tuple(float(value) for value in origin)
    faces = tuple(str(face).upper() for face in transition_faces)
    if len(faces) not in (2, 3):
        raise TransitionMeshError('Select exactly two or three transition faces.')
    if len(set(faces)) != len(faces):
        raise TransitionMeshError('Transition faces must be different.')
    for face in faces:
        if face not in FACES_3D:
            raise TransitionMeshError('Unknown transition face: %s' % face)
    raw_offsets = offsets or {}
    face_offsets = {}
    for face in FACES_3D:
        face_offsets[face] = _as_nonnegative_int(
            raw_offsets.get(face, 0), face + ' offset')
    for face in faces:
        if face_offsets[face] < 1:
            raise TransitionMeshError(
                '%s offset must be at least one coarse cell.' % face)
    i0 = face_offsets['XMIN'] if 'XMIN' in faces else 0
    i1 = nx - face_offsets['XMAX'] if 'XMAX' in faces else nx
    j0 = face_offsets['YMIN'] if 'YMIN' in faces else 0
    j1 = ny - face_offsets['YMAX'] if 'YMAX' in faces else ny
    k0 = face_offsets['ZMIN'] if 'ZMIN' in faces else 0
    k1 = nz - face_offsets['ZMAX'] if 'ZMAX' in faces else nz
    if not (0 <= i0 < i1 <= nx and 0 <= j0 < j1 <= ny and
            0 <= k0 < k1 <= nz):
        raise TransitionMeshError(
            'The face offsets leave no fine volume; reduce offsets or increase divisions.')

    coordinates = {}
    label_by_grid = {}
    next_label = 1
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                label_by_grid[(i, j, k)] = next_label
                coordinates[next_label] = (float(i), float(j), float(k))
                next_label += 1
    tetrahedra = []
    fine_cells = set((i, j, k)
                     for k in range(k0, k1)
                     for j in range(j0, j1)
                     for i in range(i0, i1))
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                source = (i, j, k)
                base = (i, j, k)
                top = label_by_grid[(i + 1, j + 1, k + 1)]
                for permutation in itertools.permutations((0, 1, 2)):
                    first = list(base)
                    first[permutation[0]] += 1
                    second = list(first)
                    second[permutation[1]] += 1
                    conn = (label_by_grid[base],
                            label_by_grid[tuple(first)],
                            label_by_grid[tuple(second)], top)
                    tetrahedra.append((_orient_tet(conn, coordinates), source))
    marked_edges = set()
    for connectivity, source in tetrahedra:
        if source in fine_cells:
            marked_edges.update(_tet_edges(connectivity))
    coordinates, tetrahedra, _, split_sources = _bisect_tetrahedra(
        coordinates, tetrahedra, marked_edges)
    ox, oy, oz = origin
    nodes = []
    logical_by_label = {}
    for label in sorted(coordinates.keys()):
        logical = coordinates[label]
        logical_by_label[label] = logical
        nodes.append((label, (ox + width * logical[0] / nx,
                              oy + height * logical[1] / ny,
                              oz + depth * logical[2] / nz)))
    elements = []
    role_labels = {'FINE_TETS': [], 'TRANSITION_TETS': [],
                   'COARSE_TETS': []}
    for index, (connectivity, source) in enumerate(tetrahedra, 1):
        elements.append((index, 'TET4', connectivity))
        if source in fine_cells:
            role_labels['FINE_TETS'].append(index)
        elif source in split_sources:
            role_labels['TRANSITION_TETS'].append(index)
        else:
            role_labels['COARSE_TETS'].append(index)
    boundary = dict((face, []) for face in FACES_3D)
    for label, logical in logical_by_label.items():
        x, y, z = logical
        if abs(x) <= 1.0e-12:
            boundary['XMIN'].append(label)
        if abs(x - nx) <= 1.0e-12:
            boundary['XMAX'].append(label)
        if abs(y) <= 1.0e-12:
            boundary['YMIN'].append(label)
        if abs(y - ny) <= 1.0e-12:
            boundary['YMAX'].append(label)
        if abs(z) <= 1.0e-12:
            boundary['ZMIN'].append(label)
        if abs(z - nz) <= 1.0e-12:
            boundary['ZMAX'].append(label)
    for face in FACES_3D:
        boundary[face] = tuple(sorted(boundary[face]))
    metadata = {
        'dimension': '3D', 'mode': '3D_%d_FACE' % len(faces),
        'transition_faces': faces, 'offsets': face_offsets,
        'fine_bounds': (i0, i1, j0, j1, k0, k1),
        'coarse_divisions': (nx, ny, nz),
        'logical_box': (0.0, float(nx), 0.0, float(ny),
                        0.0, float(nz)),
        'ratio': '2:1',
        'transition_template': 'CONFORMING_EDGE_BISECTION_TET4',
    }
    roles = dict((name, tuple(labels)) for name, labels in role_labels.items()
                 if labels)
    data = MeshData(nodes, elements, boundary, logical_by_label, metadata,
                    roles)
    validate_topology(data)
    return data


def plan_tetra_refinement(node_coordinates, element_connectivities,
                          selected_element_labels):
    """Return a conforming edit plan for a selected TET4 region."""
    coordinates = dict((int(label), tuple(float(value) for value in point))
                       for label, point in node_coordinates.items())
    selected = set(int(value) for value in selected_element_labels)
    if not selected:
        raise TransitionMeshError('Select at least one tetrahedral element.')
    tetrahedra = []
    marked_edges = set()
    known = set()
    for element_label, connectivity in element_connectivities:
        element_label = int(element_label)
        connectivity = tuple(int(value) for value in connectivity)
        if len(connectivity) != 4 or len(set(connectivity)) != 4:
            raise TransitionMeshError(
                '3-D local mode requires an all-TET4 source mesh.')
        connectivity = _orient_tet(connectivity, coordinates)
        tetrahedra.append((connectivity, element_label))
        known.add(element_label)
        if element_label in selected:
            marked_edges.update(_tet_edges(connectivity))
    if not selected.issubset(known):
        raise TransitionMeshError('A selected tetrahedron is not in the source part.')
    original_node_labels = set(coordinates.keys())
    coordinates, refined, _, split_sources = _bisect_tetrahedra(
        coordinates, tetrahedra, marked_edges)
    new_nodes = dict((label, point) for label, point in coordinates.items()
                     if label not in original_node_labels)
    replacements = {}
    for connectivity, source in refined:
        if source in split_sources:
            replacements.setdefault(source, []).append(connectivity)
    return {
        'new_nodes': new_nodes,
        'replacements': replacements,
        'affected_element_labels': tuple(sorted(split_sources)),
        'selected_element_labels': tuple(sorted(selected)),
    }


def _average_points(points):
    count = float(len(points))
    dimension = len(points[0])
    return tuple(sum(point[axis] for point in points) / count
                 for axis in range(dimension))


def _roles_by_element(element_sets):
    result = {}
    for name, labels in element_sets.items():
        for label in labels:
            result.setdefault(label, []).append(name)
    return result


def convert_surface_mesh_to_quads(mesh_data):
    """Barycentrically convert a conforming TRI3/QUAD4 mesh to all QUAD4.

    Every original edge is bisected globally.  An n-sided source element then
    produces n quadrilaterals between its vertices, edge midpoints, and cell
    centre.  Because shared edges use one midpoint object, the result is fully
    conforming and contains no hidden TRI3 elements.
    """
    if any(shape not in ('TRI3', 'QUAD4')
           for _, shape, _ in mesh_data.elements):
        raise TransitionMeshError(
            'All-quad conversion accepts TRI3/QUAD4 surface meshes only.')
    physical = dict(mesh_data.nodes)
    logical = dict(mesh_data.logical_by_label)
    next_node = max(physical.keys()) + 1 if physical else 1
    edge_midpoint = {}

    def midpoint(a, b):
        nonlocal_holder = tuple(sorted((a, b)))
        if nonlocal_holder not in edge_midpoint:
            label = midpoint.next_label
            midpoint.next_label += 1
            edge_midpoint[nonlocal_holder] = label
            physical[label] = _average_points((physical[a], physical[b]))
            logical[label] = _average_points((logical[a], logical[b]))
        return edge_midpoint[nonlocal_holder]

    midpoint.next_label = next_node
    roles_by_source = _roles_by_element(mesh_data.element_sets)
    new_elements = []
    new_roles = dict((name, []) for name in mesh_data.element_sets)
    new_roles['ALL_QUADS'] = []
    for source_label, _, connectivity in mesh_data.elements:
        centre_label = midpoint.next_label
        midpoint.next_label += 1
        physical[centre_label] = _average_points(
            tuple(physical[label] for label in connectivity))
        logical[centre_label] = _average_points(
            tuple(logical[label] for label in connectivity))
        count = len(connectivity)
        for index, vertex in enumerate(connectivity):
            previous_vertex = connectivity[(index - 1) % count]
            next_vertex = connectivity[(index + 1) % count]
            conn = (vertex, midpoint(vertex, next_vertex), centre_label,
                    midpoint(previous_vertex, vertex))
            label = len(new_elements) + 1
            new_elements.append((label, 'QUAD4', conn))
            new_roles['ALL_QUADS'].append(label)
            for role in roles_by_source.get(source_label, ()):
                new_roles[role].append(label)

    boundary = {}
    for name, chain in mesh_data.boundary_nodes.items():
        if not chain:
            boundary[name] = ()
            continue
        expanded = []
        for index, label in enumerate(chain):
            expanded.append(label)
            if index < len(chain) - 1:
                expanded.append(midpoint(label, chain[index + 1]))
        boundary[name] = tuple(expanded)
    metadata = dict(mesh_data.metadata)
    metadata['element_topology'] = 'ALL_QUAD4'
    metadata['topology_conversion'] = 'BARYCENTRIC_TRI_QUAD_TO_QUAD4'
    roles = dict((name, tuple(labels)) for name, labels in new_roles.items()
                 if labels)
    data = MeshData(
        sorted(physical.items()), new_elements, boundary, logical, metadata,
        roles)
    validate_topology(data)
    return data


def _positive_other_order(vertex, others, coordinates):
    for candidate in itertools.permutations(others):
        volume6 = _signed_tet_volume6(
            [coordinates[label] for label in
             (vertex, candidate[0], candidate[1], candidate[2])])
        if volume6 > 1.0e-14:
            return candidate
    raise TransitionMeshError('Could not orient a tetra-to-hex corner.')


def convert_tet_mesh_to_hexes(mesh_data):
    """Convert each TET4 into four conforming HEX8 elements.

    Edge midpoints and triangular-face centroids are shared globally.  Each
    tetrahedral corner becomes one eight-node hexahedron bounded by one source
    vertex, three edge midpoints, three face centroids, and the tet centroid.
    """
    if any(shape != 'TET4' for _, shape, _ in mesh_data.elements):
        raise TransitionMeshError('All-hex conversion accepts TET4 meshes only.')
    physical = dict(mesh_data.nodes)
    logical = dict(mesh_data.logical_by_label)
    next_label = [max(physical.keys()) + 1 if physical else 1]
    edge_midpoint = {}
    face_centroid = {}

    def new_point(point, logical_point):
        label = next_label[0]
        next_label[0] += 1
        physical[label] = point
        logical[label] = logical_point
        return label

    def midpoint(a, b):
        key = tuple(sorted((a, b)))
        if key not in edge_midpoint:
            edge_midpoint[key] = new_point(
                _average_points((physical[a], physical[b])),
                _average_points((logical[a], logical[b])))
        return edge_midpoint[key]

    def facecentre(a, b, c):
        key = tuple(sorted((a, b, c)))
        if key not in face_centroid:
            face_centroid[key] = new_point(
                _average_points((physical[a], physical[b], physical[c])),
                _average_points((logical[a], logical[b], logical[c])))
        return face_centroid[key]

    roles_by_source = _roles_by_element(mesh_data.element_sets)
    new_elements = []
    new_roles = dict((name, []) for name in mesh_data.element_sets)
    new_roles['ALL_HEXES'] = []
    for source_label, _, connectivity in mesh_data.elements:
        cell = new_point(
            _average_points(tuple(physical[label] for label in connectivity)),
            _average_points(tuple(logical[label] for label in connectivity)))
        for vertex in connectivity:
            others = [label for label in connectivity if label != vertex]
            a, b, c = _positive_other_order(vertex, others, logical)
            conn = (vertex, midpoint(vertex, a), facecentre(vertex, a, b),
                    midpoint(vertex, b), midpoint(vertex, c),
                    facecentre(vertex, a, c), cell,
                    facecentre(vertex, b, c))
            label = len(new_elements) + 1
            new_elements.append((label, 'HEX8', conn))
            new_roles['ALL_HEXES'].append(label)
            for role in roles_by_source.get(source_label, ()):
                new_roles[role].append(label)

    boundary = {}
    for name, original_labels in mesh_data.boundary_nodes.items():
        original = set(original_labels)
        expanded = set(original)
        for edge, label in edge_midpoint.items():
            if all(value in original for value in edge):
                expanded.add(label)
        for face, label in face_centroid.items():
            if all(value in original for value in face):
                expanded.add(label)
        boundary[name] = tuple(sorted(expanded))
    metadata = dict(mesh_data.metadata)
    metadata['element_topology'] = 'ALL_HEX8'
    metadata['topology_conversion'] = 'BARYCENTRIC_TET4_TO_4_HEX8'
    roles = dict((name, tuple(labels)) for name, labels in new_roles.items()
                 if labels)
    data = MeshData(
        sorted(physical.items()), new_elements, boundary, logical, metadata,
        roles)
    validate_topology(data)
    return data


def _decompose_hexes_to_tets(coordinates, hex_elements):
    """Decompose each HEX8 into 24 face-centred TET4 cells."""
    next_label = [max(coordinates.keys()) + 1 if coordinates else 1]
    face_centres = {}
    tetrahedra = []
    faces = ((0, 1, 2, 3), (4, 5, 6, 7),
             (0, 1, 5, 4), (1, 2, 6, 5),
             (2, 3, 7, 6), (3, 0, 4, 7))

    def add_point(point):
        label = next_label[0]
        next_label[0] += 1
        coordinates[label] = point
        return label

    for source, connectivity in hex_elements:
        if len(connectivity) != 8 or len(set(connectivity)) != 8:
            raise TransitionMeshError('All-hex local mode found an invalid HEX8.')
        cell = add_point(_average_points(
            tuple(coordinates[label] for label in connectivity)))
        for face_indices in faces:
            cycle = tuple(connectivity[index] for index in face_indices)
            key = tuple(sorted(cycle))
            if key not in face_centres:
                face_centres[key] = add_point(_average_points(
                    tuple(coordinates[label] for label in cycle)))
            face = face_centres[key]
            for index in range(4):
                conn = (cell, cycle[index], cycle[(index + 1) % 4], face)
                tetrahedra.append((_orient_tet(conn, coordinates), source))
    return coordinates, tetrahedra


def refine_solid_mesh_to_all_hexes(node_coordinates, elements,
                                    selected_element_labels):
    """Locally refine an all-TET4 or all-HEX8 source and return all HEX8.

    The complete output mesh is rebuilt.  This is necessary: converting only
    the selected volume would leave nonmatching triangular and quadrilateral
    faces at the interface.
    """
    coordinates = dict((int(label), tuple(float(value) for value in point))
                       for label, point in node_coordinates.items())
    selected = set(int(value) for value in selected_element_labels)
    if not selected:
        raise TransitionMeshError('Select at least one solid element.')
    normalized = []
    shapes = set()
    known = set()
    for element_label, connectivity in elements:
        element_label = int(element_label)
        connectivity = tuple(int(value) for value in connectivity)
        shape = 'TET4' if len(connectivity) == 4 else \
            'HEX8' if len(connectivity) == 8 else 'UNKNOWN'
        if shape == 'UNKNOWN' or len(set(connectivity)) != len(connectivity):
            raise TransitionMeshError(
                'All-hex local mode accepts a uniform TET4 or HEX8 source.')
        normalized.append((element_label, connectivity))
        shapes.add(shape)
        known.add(element_label)
    if len(shapes) != 1:
        raise TransitionMeshError(
            'All-hex local mode requires one source shape: all TET4 or all HEX8.')
    if not selected.issubset(known):
        raise TransitionMeshError('A selected element is not in the source part.')
    source_shape = list(shapes)[0]
    if source_shape == 'TET4':
        tetrahedra = [(_orient_tet(conn, coordinates), label)
                      for label, conn in normalized]
    else:
        coordinates, tetrahedra = _decompose_hexes_to_tets(
            coordinates, normalized)
    marked_edges = set()
    for connectivity, source in tetrahedra:
        if source in selected:
            marked_edges.update(_tet_edges(connectivity))
    coordinates, refined, _, split_sources = _bisect_tetrahedra(
        coordinates, tetrahedra, marked_edges)
    nodes = sorted(coordinates.items())
    tet_elements = []
    roles = {'LOCAL_FINE_SOURCE': [], 'LOCAL_CLOSURE_SOURCE': [],
             'LOCAL_COARSE_SOURCE': []}
    for label, (connectivity, source) in enumerate(refined, 1):
        tet_elements.append((label, 'TET4', connectivity))
        if source in selected:
            roles['LOCAL_FINE_SOURCE'].append(label)
        elif source in split_sources:
            roles['LOCAL_CLOSURE_SOURCE'].append(label)
        else:
            roles['LOCAL_COARSE_SOURCE'].append(label)
    metadata = {
        'dimension': '3D', 'mode': 'LOCAL_ALL_HEX8',
        'ratio': '2:1', 'source_shape': source_shape,
        'selected_source_elements': len(selected),
        'closure_source_elements': len(split_sources - selected),
    }
    tet_data = MeshData(
        nodes, tet_elements, {}, dict(coordinates), metadata,
        dict((name, tuple(labels)) for name, labels in roles.items()
             if labels))
    validate_topology(tet_data)
    return convert_tet_mesh_to_hexes(tet_data)


def _cluster_coordinate_levels(values, tolerance):
    ordered = sorted(float(value) for value in values)
    levels = []
    for value in ordered:
        if not levels or abs(value - levels[-1]) > tolerance:
            levels.append(value)
    return tuple(levels)


def remesh_structured_hex_part_regular(node_coordinates, elements,
                                       selected_element_labels,
                                       sweep_axis='AUTO',
                                       min_scaled_jacobian=0.20,
                                       max_aspect_ratio=8.0,
                                       tolerance=1.0e-8):
    """Regularly remesh a complete Cartesian HEX8 brick around a picked box.

    This is the safe local all-hex route.  The source is not edited: the whole
    structured brick is rebuilt in a new orphan-mesh part, while the picked
    rectangular element box defines the fine volume.  Non-Cartesian, holed,
    incomplete, or mixed-element sources are rejected instead of falling back
    to centroid-based tetra-to-hex conversion.
    """
    coordinates = dict((int(label), tuple(float(value) for value in point))
                       for label, point in node_coordinates.items())
    normalized = []
    for label, connectivity in elements:
        connectivity = tuple(int(value) for value in connectivity)
        if len(connectivity) != 8 or len(set(connectivity)) != 8:
            raise TransitionMeshError(
                'Regular local all-hex mode requires an all-HEX8 source part.')
        normalized.append((int(label), connectivity))
    if not normalized:
        raise TransitionMeshError('The source part contains no HEX8 elements.')
    scale = max(1.0, max(abs(value) for point in coordinates.values()
                         for value in point))
    absolute_tolerance = tolerance * scale
    levels = []
    for axis in range(3):
        levels.append(_cluster_coordinate_levels(
            (point[axis] for point in coordinates.values()),
            absolute_tolerance))
    if any(len(axis_levels) < 2 for axis_levels in levels):
        raise TransitionMeshError('The structured HEX8 source is degenerate.')

    def level_index(value, axis):
        candidates = [(abs(value - level), index)
                      for index, level in enumerate(levels[axis])]
        distance, index = min(candidates)
        if distance > absolute_tolerance:
            raise TransitionMeshError(
                'A source node is not on the detected Cartesian grid.')
        return index

    index_by_node = dict((label, tuple(level_index(point[axis], axis)
                                       for axis in range(3)))
                         for label, point in coordinates.items())
    cells = {}
    element_to_cell = {}
    for label, connectivity in normalized:
        indices = [index_by_node[node] for node in connectivity]
        lows = tuple(min(index[axis] for index in indices)
                     for axis in range(3))
        highs = tuple(max(index[axis] for index in indices)
                      for axis in range(3))
        if any(highs[axis] - lows[axis] != 1 for axis in range(3)):
            raise TransitionMeshError(
                'A source HEX8 does not occupy one Cartesian grid cell.')
        expected = set(itertools.product(
            (lows[0], highs[0]), (lows[1], highs[1]),
            (lows[2], highs[2])))
        if set(indices) != expected:
            raise TransitionMeshError(
                'A source HEX8 has a non-Cartesian corner arrangement.')
        if lows in cells:
            raise TransitionMeshError('Two source HEX8 cells overlap.')
        cells[lows] = label
        element_to_cell[label] = lows
    counts = tuple(len(axis_levels) - 1 for axis_levels in levels)
    expected_cells = set(itertools.product(
        range(counts[0]), range(counts[1]), range(counts[2])))
    if set(cells.keys()) != expected_cells:
        raise TransitionMeshError(
            'Regular local all-hex mode requires one complete brick without holes.')
    for axis in range(3):
        differences = [levels[axis][index + 1] - levels[axis][index]
                       for index in range(counts[axis])]
        average = sum(differences) / float(len(differences))
        if any(abs(value - average) > tolerance * max(1.0, abs(average))
               for value in differences):
            raise TransitionMeshError(
                'Regular local all-hex mode currently requires uniform '
                'Cartesian source spacing.')

    selected = set(int(value) for value in selected_element_labels)
    if not selected or not selected.issubset(set(element_to_cell.keys())):
        raise TransitionMeshError('Select HEX8 elements from the source part.')
    selected_cells = [element_to_cell[label] for label in selected]
    low = tuple(min(cell[axis] for cell in selected_cells)
                for axis in range(3))
    high = tuple(max(cell[axis] for cell in selected_cells) + 1
                 for axis in range(3))
    expected_selected = set(itertools.product(
        range(low[0], high[0]), range(low[1], high[1]),
        range(low[2], high[2])))
    if set(selected_cells) != expected_selected:
        raise TransitionMeshError(
            'Picked HEX8 elements must form one rectangular structured box.')
    faces = []
    offsets = {}
    axis_names = ('X', 'Y', 'Z')
    for axis, name in enumerate(axis_names):
        if low[axis] > 0:
            faces.append(name + 'MIN')
            offsets[name + 'MIN'] = low[axis]
        if high[axis] < counts[axis]:
            faces.append(name + 'MAX')
            offsets[name + 'MAX'] = counts[axis] - high[axis]
    if not faces:
        raise TransitionMeshError(
            'The picked box is the complete part; no local transition is needed.')
    dimensions = tuple(levels[axis][-1] - levels[axis][0]
                       for axis in range(3))
    origin = tuple(levels[axis][0] for axis in range(3))
    data = create_regular_solid_mesh(
        dimensions[0], dimensions[1], dimensions[2],
        counts[0], counts[1], counts[2], faces, offsets,
        origin=origin, sweep_axis=sweep_axis,
        min_scaled_jacobian=min_scaled_jacobian,
        max_aspect_ratio=max_aspect_ratio)
    data.metadata['mode'] = 'LOCAL_STRUCTURED_REGULAR_ALL_HEX8'
    data.metadata['selected_source_elements'] = len(selected)
    data.metadata['selected_source_bounds'] = low + high
    data.metadata['source_shape'] = 'HEX8_STRUCTURED_BRICK'
    return data


def _edge_ratio(points, edges):
    lengths = [_distance(points[a], points[b]) for a, b in edges]
    minimum = min(lengths)
    if minimum <= 1.0e-14:
        return float('inf')
    return max(lengths) / minimum


def _quad_scaled_jacobian(points):
    result = []
    for index in range(4):
        previous_vector = _vsub(points[(index - 1) % 4], points[index])
        next_vector = _vsub(points[(index + 1) % 4], points[index])
        denominator = _norm(previous_vector) * _norm(next_vector)
        if denominator <= 1.0e-14:
            return 0.0
        result.append(_norm(_cross(next_vector, previous_vector)) /
                      denominator)
    return min(result)


def _hex_scaled_jacobian(points):
    # Positively oriented edge triples for the standard Abaqus HEX8 ordering.
    triples = ((1, 3, 4), (2, 0, 5), (3, 1, 6), (0, 2, 7),
               (7, 5, 0), (4, 6, 1), (5, 7, 2), (6, 4, 3))
    result = []
    for index, neighbors in enumerate(triples):
        a = _vsub(points[neighbors[0]], points[index])
        b = _vsub(points[neighbors[1]], points[index])
        c = _vsub(points[neighbors[2]], points[index])
        denominator = _norm(a) * _norm(b) * _norm(c)
        if denominator <= 1.0e-14:
            return -1.0
        result.append(_dot(_cross(a, b), c) / denominator)
    return min(result)


def mesh_quality_report(mesh_data):
    """Return minimum scaled Jacobian and maximum edge aspect ratio."""
    coordinates = dict(mesh_data.nodes)
    minimum_jacobian = 1.0
    maximum_aspect = 1.0
    worst_jacobian_element = None
    worst_aspect_element = None
    quad_edges = ((0, 1), (1, 2), (2, 3), (3, 0))
    hex_edges = ((0, 1), (1, 2), (2, 3), (3, 0),
                 (4, 5), (5, 6), (6, 7), (7, 4),
                 (0, 4), (1, 5), (2, 6), (3, 7))
    supported = 0
    for label, shape, connectivity in mesh_data.elements:
        if shape == 'QUAD4':
            points = [coordinates[value] for value in connectivity]
            jacobian = _quad_scaled_jacobian(points)
            aspect = _edge_ratio(points, quad_edges)
        elif shape == 'HEX8':
            points = [coordinates[value] for value in connectivity]
            jacobian = _hex_scaled_jacobian(points)
            aspect = _edge_ratio(points, hex_edges)
        else:
            continue
        supported += 1
        if jacobian < minimum_jacobian:
            minimum_jacobian = jacobian
            worst_jacobian_element = label
        if aspect > maximum_aspect:
            maximum_aspect = aspect
            worst_aspect_element = label
    if not supported:
        raise TransitionMeshError(
            'Quality report requires QUAD4 or HEX8 elements.')
    return {
        'minimum_scaled_jacobian': minimum_jacobian,
        'maximum_edge_aspect_ratio': maximum_aspect,
        'worst_jacobian_element': worst_jacobian_element,
        'worst_aspect_element': worst_aspect_element,
        'checked_elements': supported,
    }


def enforce_quality(mesh_data, min_scaled_jacobian=0.20,
                    max_aspect_ratio=8.0):
    """Reject a regular mesh that misses the requested engineering limits."""
    minimum = float(min_scaled_jacobian)
    maximum = float(max_aspect_ratio)
    if not 0.0 <= minimum < 1.0:
        raise TransitionMeshError(
            'Minimum scaled Jacobian must be in [0, 1).')
    if maximum <= 1.0:
        raise TransitionMeshError(
            'Maximum aspect ratio must be greater than 1.')
    report = mesh_quality_report(mesh_data)
    mesh_data.metadata['quality_report'] = report
    if report['minimum_scaled_jacobian'] < minimum:
        raise TransitionMeshError(
            'Regular mesh minimum scaled Jacobian %.4g is below %.4g '
            '(element %s).' %
            (report['minimum_scaled_jacobian'], minimum,
             report['worst_jacobian_element']))
    if report['maximum_edge_aspect_ratio'] > maximum:
        raise TransitionMeshError(
            'Regular mesh maximum edge aspect ratio %.4g exceeds %.4g '
            '(element %s).' %
            (report['maximum_edge_aspect_ratio'], maximum,
             report['worst_aspect_element']))
    return report


def validate_topology(mesh_data):
    """Validate labels, connectivity, facet multiplicity and hanging nodes."""
    node_labels = set(item[0] for item in mesh_data.nodes)
    if len(node_labels) != len(mesh_data.nodes):
        raise TransitionMeshError('Duplicate node labels were generated.')
    if any(shape == 'HEX8' for _, shape, _ in mesh_data.elements):
        return _validate_hex_topology(mesh_data, node_labels)
    if any(shape == 'TET4' for _, shape, _ in mesh_data.elements):
        return _validate_tetra_topology(mesh_data, node_labels)
    edge_use = {}
    for _, shape, connectivity in mesh_data.elements:
        expected = 4 if shape == 'QUAD4' else 3 if shape == 'TRI3' else 0
        if expected == 0 or len(connectivity) != expected or \
                len(set(connectivity)) != expected:
            raise TransitionMeshError('Invalid %s connectivity.' % shape)
        if any(label not in node_labels for label in connectivity):
            raise TransitionMeshError('Element refers to an unknown node.')
        for index in range(expected):
            edge = tuple(sorted((connectivity[index],
                                 connectivity[(index + 1) % expected])))
            edge_use[edge] = edge_use.get(edge, 0) + 1
    if edge_use and max(edge_use.values()) > 2:
        raise TransitionMeshError('A mesh edge is shared by more than two elements.')
    logical = mesh_data.logical_by_label
    logical_points = set(logical.values())
    for edge in edge_use:
        a = logical[edge[0]]
        b = logical[edge[1]]
        dx, dy = b[0] - a[0], b[1] - a[1]
        if int(dx) == dx and int(dy) == dy:
            steps = _gcd(abs(int(dx)), abs(int(dy)))
            if steps > 1:
                sx, sy = dx / steps, dy / steps
                for n in range(1, steps):
                    if (a[0] + n * sx, a[1] + n * sy) in logical_points:
                        raise TransitionMeshError(
                            'A hanging node lies inside element edge %s.' % (edge,))
    return True


def _hex_jacobian(points, xi, eta, zeta):
    natural = ((-1.0, -1.0, -1.0), (1.0, -1.0, -1.0),
               (1.0, 1.0, -1.0), (-1.0, 1.0, -1.0),
               (-1.0, -1.0, 1.0), (1.0, -1.0, 1.0),
               (1.0, 1.0, 1.0), (-1.0, 1.0, 1.0))
    derivatives = [[], [], []]
    for component in range(3):
        derivatives[0].append(sum(
            points[index][component] * natural[index][0] / 8.0 *
            (1.0 + natural[index][1] * eta) *
            (1.0 + natural[index][2] * zeta)
            for index in range(8)))
        derivatives[1].append(sum(
            points[index][component] * natural[index][1] / 8.0 *
            (1.0 + natural[index][0] * xi) *
            (1.0 + natural[index][2] * zeta)
            for index in range(8)))
        derivatives[2].append(sum(
            points[index][component] * natural[index][2] / 8.0 *
            (1.0 + natural[index][0] * xi) *
            (1.0 + natural[index][1] * eta)
            for index in range(8)))
    return _dot(derivatives[0], _cross(derivatives[1], derivatives[2]))


def _hex_min_sampled_jacobian(points):
    gauss = 1.0 / math.sqrt(3.0)
    samples = [(0.0, 0.0, 0.0)]
    samples.extend(itertools.product((-gauss, gauss), repeat=3))
    return min(_hex_jacobian(points, xi, eta, zeta)
               for xi, eta, zeta in samples)


def _validate_hex_topology(mesh_data, node_labels):
    logical = mesh_data.logical_by_label
    face_indices = ((0, 1, 2, 3), (4, 5, 6, 7),
                    (0, 1, 5, 4), (1, 2, 6, 5),
                    (2, 3, 7, 6), (3, 0, 4, 7))
    face_use = {}
    for _, shape, connectivity in mesh_data.elements:
        if shape != 'HEX8' or len(connectivity) != 8 or \
                len(set(connectivity)) != 8:
            raise TransitionMeshError('An all-hex mesh contains an invalid element.')
        if any(label not in node_labels for label in connectivity):
            raise TransitionMeshError('Element refers to an unknown node.')
        jacobian = _hex_min_sampled_jacobian(
            [logical[label] for label in connectivity])
        if jacobian <= 1.0e-14:
            raise TransitionMeshError(
                'A HEX8 has a non-positive sampled Jacobian.')
        for indices in face_indices:
            face = tuple(sorted(connectivity[index] for index in indices))
            face_use[face] = face_use.get(face, 0) + 1
    if face_use and max(face_use.values()) > 2:
        raise TransitionMeshError('A HEX8 face is shared by more than two elements.')
    logical_box = mesh_data.metadata.get('logical_box')
    if logical_box:
        xmin, xmax, ymin, ymax, zmin, zmax = logical_box
        for face, use in face_use.items():
            if use != 1:
                continue
            points = [logical[label] for label in face]
            on_outer = (all(abs(p[0] - xmin) <= 1.0e-12 for p in points) or
                        all(abs(p[0] - xmax) <= 1.0e-12 for p in points) or
                        all(abs(p[1] - ymin) <= 1.0e-12 for p in points) or
                        all(abs(p[1] - ymax) <= 1.0e-12 for p in points) or
                        all(abs(p[2] - zmin) <= 1.0e-12 for p in points) or
                        all(abs(p[2] - zmax) <= 1.0e-12 for p in points))
            if not on_outer:
                raise TransitionMeshError(
                    'An unmatched HEX8 face lies inside the solid.')
    return True


def _validate_tetra_topology(mesh_data, node_labels):
    logical = mesh_data.logical_by_label
    face_use = {}
    for _, shape, connectivity in mesh_data.elements:
        if shape != 'TET4' or len(connectivity) != 4 or \
                len(set(connectivity)) != 4:
            raise TransitionMeshError('A 3-D tetra mesh contains an invalid element.')
        if any(label not in node_labels for label in connectivity):
            raise TransitionMeshError('Element refers to an unknown node.')
        volume6 = _signed_tet_volume6([logical[label]
                                      for label in connectivity])
        if volume6 <= 1.0e-14:
            raise TransitionMeshError('A tetrahedron has non-positive volume.')
        for face in itertools.combinations(connectivity, 3):
            key = tuple(sorted(face))
            face_use[key] = face_use.get(key, 0) + 1
    if face_use and max(face_use.values()) > 2:
        raise TransitionMeshError('A tetra face is shared by more than two elements.')
    logical_box = mesh_data.metadata.get('logical_box')
    if logical_box:
        xmin, xmax, ymin, ymax, zmin, zmax = logical_box
        for face, use in face_use.items():
            if use != 1:
                continue
            points = [logical[label] for label in face]
            on_outer = (all(abs(p[0] - xmin) <= 1.0e-12 for p in points) or
                        all(abs(p[0] - xmax) <= 1.0e-12 for p in points) or
                        all(abs(p[1] - ymin) <= 1.0e-12 for p in points) or
                        all(abs(p[1] - ymax) <= 1.0e-12 for p in points) or
                        all(abs(p[2] - zmin) <= 1.0e-12 for p in points) or
                        all(abs(p[2] - zmax) <= 1.0e-12 for p in points))
            if not on_outer:
                raise TransitionMeshError(
                    'An unmatched tetra face lies inside the solid; the mesh is not conforming.')
    return True


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a
