# -*- coding: utf-8 -*-
from __future__ import division

import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from transition_mesh_core import (TransitionMeshError,
                                  convert_surface_mesh_to_quads,
                                  convert_tet_mesh_to_hexes,
                                  create_matching_face_mesh,
                                  create_plate_mesh,
                                  create_regular_matching_face_mesh,
                                  create_regular_plate_mesh,
                                  create_regular_solid_mesh,
                                  create_solid_mesh,
                                  extract_four_sided_patch_boundary,
                                  mesh_quality_report,
                                  plan_tetra_refinement,
                                  remesh_structured_hex_part_regular,
                                  refine_solid_mesh_to_all_hexes,
                                  validate_topology)


def signed_xy_area(points):
    area = 0.0
    for index, point in enumerate(points):
        nxt = points[(index + 1) % len(points)]
        area += point[0] * nxt[1] - nxt[0] * point[1]
    return 0.5 * area


class PlateMeshTests(unittest.TestCase):

    def test_two_selected_sides(self):
        data = create_plate_mesh(
            width=80.0, height=60.0, nx=8, ny=6,
            transition_sides=('LEFT', 'BOTTOM'),
            offsets={'LEFT': 2, 'BOTTOM': 2})
        self.assertEqual(data.metadata['fine_bounds'], (2, 8, 2, 6))
        self.assertGreater(data.count_shape('QUAD4'), 0)
        self.assertGreater(data.count_shape('TRI3'), 0)
        self.assertTrue(validate_topology(data))
        self.assertEqual(len(data.boundary_nodes['LEFT']), 7)
        self.assertEqual(len(data.boundary_nodes['RIGHT']), 11)

    def test_three_selected_sides(self):
        data = create_plate_mesh(
            width=100.0, height=80.0, nx=10, ny=8,
            transition_sides=('LEFT', 'RIGHT', 'BOTTOM'),
            offsets={'LEFT': 2, 'RIGHT': 2, 'BOTTOM': 1})
        self.assertEqual(data.metadata['fine_bounds'], (2, 8, 1, 8))
        self.assertEqual(data.metadata['mode'], '3_SIDE')
        self.assertTrue(validate_topology(data))

    def test_regular_interface_contains_trapezoid_quads(self):
        data = create_plate_mesh(
            width=80.0, height=60.0, nx=8, ny=6,
            transition_sides=('LEFT', 'BOTTOM'),
            offsets={'LEFT': 2, 'BOTTOM': 2})
        labels = data.element_sets['TRANSITION_TRAPEZOIDS']
        self.assertGreater(len(labels), 0)
        shapes = dict((label, shape)
                      for label, shape, _ in data.elements)
        self.assertTrue(all(shapes[label] == 'QUAD4' for label in labels))
        self.assertEqual(data.metadata['transition_template'],
                         'TWO_TRAPEZOIDS_PLUS_TRIANGLE')

    def test_optional_all_quad_conversion_has_no_triangles(self):
        mixed = create_plate_mesh(
            80.0, 60.0, 8, 6, ('LEFT', 'BOTTOM'),
            {'LEFT': 2, 'BOTTOM': 2})
        converted = convert_surface_mesh_to_quads(mixed)
        self.assertEqual(set(shape for _, shape, _ in converted.elements),
                         {'QUAD4'})
        expected = sum(4 if shape == 'QUAD4' else 3
                       for _, shape, _ in mixed.elements)
        self.assertEqual(len(converted.elements), expected)
        self.assertIn('ALL_QUADS', converted.element_sets)
        self.assertEqual(converted.metadata['element_topology'], 'ALL_QUAD4')
        self.assertTrue(validate_topology(converted))

    def test_regular_all_quad_uses_paired_template_without_centroid_fans(self):
        data = create_regular_plate_mesh(
            100.0, 80.0, 10, 8, ('LEFT', 'RIGHT', 'BOTTOM'),
            {'LEFT': 2, 'RIGHT': 2, 'BOTTOM': 2})
        self.assertEqual(set(shape for _, shape, _ in data.elements),
                         {'QUAD4'})
        self.assertEqual(data.metadata['mesh_strategy'],
                         'REGULAR_MAPPED_TEMPLATE')
        self.assertEqual(data.metadata['transition_template'],
                         'EVEN_PAIR_6_QUAD')
        self.assertIn('REGULAR_TEMPLATE_QUADS', data.element_sets)
        report = mesh_quality_report(data)
        self.assertGreater(report['minimum_scaled_jacobian'], 0.70)
        self.assertLessEqual(report['maximum_edge_aspect_ratio'], 2.01)
        self.assertTrue(validate_topology(data))

    def test_regular_template_rejects_odd_tangential_span(self):
        with self.assertRaises(TransitionMeshError):
            create_regular_plate_mesh(
                40.0, 30.0, 4, 3, ('LEFT', 'BOTTOM'),
                {'LEFT': 1, 'BOTTOM': 1})

    def test_duplicate_side_is_rejected(self):
        with self.assertRaises(TransitionMeshError):
            create_plate_mesh(10, 10, 4, 4,
                              ('LEFT', 'LEFT'), {'LEFT': 1})

    def test_offsets_cannot_remove_fine_region(self):
        with self.assertRaises(TransitionMeshError):
            create_plate_mesh(
                10, 10, 4, 4, ('LEFT', 'RIGHT'),
                {'LEFT': 2, 'RIGHT': 2})

    def test_all_element_areas_are_positive(self):
        data = create_plate_mesh(
            120, 60, 12, 6, ('LEFT', 'BOTTOM'),
            {'LEFT': 3, 'BOTTOM': 2})
        points = dict(data.nodes)
        for _, _, connectivity in data.elements:
            polygon = [points[label] for label in connectivity]
            self.assertGreater(signed_xy_area(polygon), 0.0)


class MatchingFaceTests(unittest.TestCase):

    def setUp(self):
        self.bottom = [(0, 0, 0), (1, 0, 0), (3, 0, 0),
                       (6, 0, 0), (10, 0, 0), (15, 0, 0), (20, 0, 0)]
        self.top = [(0, 10, 0), (1, 10, 0), (3, 10, 0),
                    (6, 10, 0), (10, 10, 0), (15, 10, 0), (20, 10, 0)]
        self.left = [(0, 0, 0), (0, 2, 0), (0, 5, 0),
                     (0, 7, 0), (0, 9, 0), (0, 10, 0)]
        self.right = [(20, 0, 0), (20, 2, 0), (20, 5, 0),
                      (20, 7, 0), (20, 9, 0), (20, 10, 0)]

    def test_copies_all_boundary_coordinates_exactly(self):
        data = create_matching_face_mesh(
            self.bottom, self.right, self.top, self.left,
            fine_i0=2, fine_i1=4, fine_j0=1, fine_j1=4)
        points = dict(data.nodes)
        expected = {'BOTTOM': self.bottom, 'RIGHT': self.right,
                    'TOP': self.top, 'LEFT': self.left}
        for side in expected:
            actual = [points[label] for label in data.boundary_nodes[side]]
            self.assertEqual(actual, expected[side])
        self.assertTrue(validate_topology(data))

    def test_mismatched_opposite_edge_counts_are_rejected(self):
        with self.assertRaises(TransitionMeshError):
            create_matching_face_mesh(
                self.bottom, self.right, self.top[:-1], self.left,
                2, 4, 1, 4)

    def test_matching_mesh_element_areas_are_positive(self):
        data = create_matching_face_mesh(
            self.bottom, self.right, self.top, self.left,
            fine_i0=2, fine_i1=4, fine_j0=1, fine_j1=4)
        points = dict(data.nodes)
        for _, _, connectivity in data.elements:
            polygon = [points[label] for label in connectivity]
            self.assertGreater(signed_xy_area(polygon), 0.0)

    def test_fine_box_must_not_touch_boundary(self):
        with self.assertRaises(TransitionMeshError):
            create_matching_face_mesh(
                self.bottom, self.right, self.top, self.left,
                0, 4, 1, 4)

    def test_regular_matching_patch_preserves_boundary_and_is_all_quad(self):
        data = create_regular_matching_face_mesh(
            self.bottom, self.right, self.top, self.left,
            fine_i0=2, fine_i1=4, fine_j0=1, fine_j1=3,
            max_aspect_ratio=20.0)
        self.assertEqual(set(shape for _, shape, _ in data.elements),
                         {'QUAD4'})
        points = dict(data.nodes)
        expected = {'BOTTOM': self.bottom, 'RIGHT': self.right,
                    'TOP': self.top, 'LEFT': self.left}
        for side in expected:
            self.assertEqual([points[label]
                              for label in data.boundary_nodes[side]],
                             expected[side])


class PatchBoundaryTests(unittest.TestCase):

    def test_extracts_four_sides_from_selected_quad_block(self):
        coordinates = {}
        label = 1
        labels = {}
        for j in range(5):
            for i in range(6):
                labels[(i, j)] = label
                coordinates[label] = (float(i), float(j), 0.0)
                label += 1
        connectivities = []
        for j in range(4):
            for i in range(5):
                connectivities.append((labels[(i, j)], labels[(i + 1, j)],
                                       labels[(i + 1, j + 1)],
                                       labels[(i, j + 1)]))
        chains = extract_four_sided_patch_boundary(connectivities,
                                                   coordinates)
        self.assertEqual(sorted(len(chain) for chain in chains),
                         [5, 5, 6, 6])
        self.assertEqual(chains[0][0], min(labels.values()))


class SolidMeshTests(unittest.TestCase):

    def test_three_direction_solid_is_conforming(self):
        data = create_solid_mesh(
            60.0, 40.0, 20.0, 4, 4, 3,
            ('XMIN', 'YMIN', 'ZMIN'),
            {'XMIN': 1, 'YMIN': 1, 'ZMIN': 1})
        self.assertEqual(data.metadata['mode'], '3D_3_FACE')
        self.assertGreater(data.count_shape('TET4'), 6 * 4 * 4 * 3)
        self.assertIn('FINE_TETS', data.element_sets)
        self.assertIn('TRANSITION_TETS', data.element_sets)
        self.assertTrue(validate_topology(data))

    def test_duplicate_solid_face_is_rejected(self):
        with self.assertRaises(TransitionMeshError):
            create_solid_mesh(10, 10, 10, 3, 3, 3,
                              ('XMIN', 'XMIN'), {'XMIN': 1})

    def test_selected_tet_refinement_closes_to_neighbor(self):
        coordinates = {
            1: (0.0, 0.0, 0.0), 2: (1.0, 0.0, 0.0),
            3: (0.0, 1.0, 0.0), 4: (0.0, 0.0, 1.0),
            5: (0.0, 0.0, -1.0),
        }
        elements = [(10, (1, 2, 3, 4)),
                    (11, (1, 3, 2, 5))]
        plan = plan_tetra_refinement(coordinates, elements, (10,))
        self.assertIn(10, plan['affected_element_labels'])
        self.assertIn(11, plan['affected_element_labels'])
        self.assertGreater(len(plan['new_nodes']), 0)
        self.assertGreater(len(plan['replacements'][10]), 1)

    def test_optional_all_hex_conversion_has_only_hex8(self):
        tetra = create_solid_mesh(
            30.0, 20.0, 10.0, 3, 3, 2,
            ('XMIN', 'YMIN', 'ZMIN'),
            {'XMIN': 1, 'YMIN': 1, 'ZMIN': 1})
        hexa = convert_tet_mesh_to_hexes(tetra)
        self.assertEqual(set(shape for _, shape, _ in hexa.elements),
                         {'HEX8'})
        self.assertEqual(len(hexa.elements), 4 * len(tetra.elements))
        self.assertIn('ALL_HEXES', hexa.element_sets)
        self.assertEqual(hexa.metadata['element_topology'], 'ALL_HEX8')
        self.assertTrue(validate_topology(hexa))

    def test_regular_xyz_solid_is_mapped_swept_all_hex(self):
        data = create_regular_solid_mesh(
            60.0, 40.0, 20.0, 6, 4, 4,
            ('XMIN', 'YMIN', 'ZMIN'),
            {'XMIN': 2, 'YMIN': 2, 'ZMIN': 1})
        self.assertEqual(set(shape for _, shape, _ in data.elements),
                         {'HEX8'})
        self.assertEqual(data.metadata['mesh_strategy'],
                         'REGULAR_MAPPED_SWEEP')
        self.assertEqual(data.metadata['sweep_axis'], 'Z')
        self.assertEqual(data.metadata['sweep_axis_strategy'],
                         'PAIRED_LAYER_STEP')
        self.assertLess(len(data.elements), 1000)
        self.assertTrue(validate_topology(data))

    def test_regular_local_hex_remesh_requires_structured_box(self):
        coordinates = {}
        labels = {}
        label = 1
        for k in range(5):
            for j in range(7):
                for i in range(7):
                    labels[(i, j, k)] = label
                    coordinates[label] = (float(i), float(j), float(k))
                    label += 1
        elements = []
        cells = {}
        label = 1
        for k in range(4):
            for j in range(6):
                for i in range(6):
                    conn = (labels[(i, j, k)], labels[(i + 1, j, k)],
                            labels[(i + 1, j + 1, k)], labels[(i, j + 1, k)],
                            labels[(i, j, k + 1)], labels[(i + 1, j, k + 1)],
                            labels[(i + 1, j + 1, k + 1)],
                            labels[(i, j + 1, k + 1)])
                    elements.append((label, conn))
                    cells[(i, j, k)] = label
                    label += 1
        selected = tuple(cells[(i, j, k)]
                         for k in range(1, 3)
                         for j in range(2, 4)
                         for i in range(2, 4))
        data = remesh_structured_hex_part_regular(
            coordinates, elements, selected)
        self.assertEqual(set(shape for _, shape, _ in data.elements),
                         {'HEX8'})
        self.assertEqual(data.metadata['mode'],
                         'LOCAL_STRUCTURED_REGULAR_ALL_HEX8')
        self.assertEqual(data.metadata['selected_source_elements'], 8)
        self.assertTrue(validate_topology(data))

    def test_local_all_hex_accepts_existing_hex8_source(self):
        coordinates = {}
        label = 1
        labels = {}
        for k in range(2):
            for j in range(2):
                for i in range(3):
                    labels[(i, j, k)] = label
                    coordinates[label] = (float(i), float(j), float(k))
                    label += 1
        elements = []
        for i in range(2):
            elements.append((i + 1, (
                labels[(i, 0, 0)], labels[(i + 1, 0, 0)],
                labels[(i + 1, 1, 0)], labels[(i, 1, 0)],
                labels[(i, 0, 1)], labels[(i + 1, 0, 1)],
                labels[(i + 1, 1, 1)], labels[(i, 1, 1)])))
        result = refine_solid_mesh_to_all_hexes(
            coordinates, elements, (1,))
        self.assertEqual(result.metadata['source_shape'], 'HEX8')
        self.assertEqual(set(shape for _, shape, _ in result.elements),
                         {'HEX8'})
        self.assertGreater(
            len(result.element_sets.get('LOCAL_CLOSURE_SOURCE', ())), 0)
        self.assertTrue(validate_topology(result))
        points = dict(result.nodes)
        face_indices = ((0, 1, 2, 3), (4, 5, 6, 7),
                        (0, 1, 5, 4), (1, 2, 6, 5),
                        (2, 3, 7, 6), (3, 0, 4, 7))
        face_use = {}
        for _, _, connectivity in result.elements:
            for indices in face_indices:
                face = tuple(sorted(connectivity[index]
                                    for index in indices))
                face_use[face] = face_use.get(face, 0) + 1
        for face, use in face_use.items():
            if use != 1:
                continue
            face_points = [points[label] for label in face]
            self.assertTrue(
                all(abs(point[0]) < 1.0e-10 for point in face_points) or
                all(abs(point[0] - 2.0) < 1.0e-10 for point in face_points) or
                all(abs(point[1]) < 1.0e-10 for point in face_points) or
                all(abs(point[1] - 1.0) < 1.0e-10 for point in face_points) or
                all(abs(point[2]) < 1.0e-10 for point in face_points) or
                all(abs(point[2] - 1.0) < 1.0e-10 for point in face_points))


if __name__ == '__main__':
    unittest.main()
