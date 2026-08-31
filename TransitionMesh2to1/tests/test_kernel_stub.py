# -*- coding: utf-8 -*-
"""Lightweight API-shape test for the Abaqus kernel adapter."""
from __future__ import division

import os
import sys
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


class ObjectArray(list):

    def sequenceFromLabels(self, labels):
        wanted = set(labels)
        return ObjectArray(item for item in self if item.label in wanted)


class FakeNode(object):

    def __init__(self, coordinates, label):
        self.coordinates = tuple(coordinates)
        self.label = label


class FakeElement(object):

    def __init__(self, nodes, shape, label):
        self.nodes = tuple(nodes)
        self.shape = shape
        self.label = label

    def getNodes(self):
        return self.nodes


class FakePart(object):

    def __init__(self, model, name, dimensionality, part_type):
        self.model = model
        self.name = name
        self.dimensionality = dimensionality
        self.part_type = part_type
        self.nodes = ObjectArray()
        self.elements = ObjectArray()
        self.sets = {}
        self.element_types = None

    def Node(self, coordinates, label):
        node = FakeNode(coordinates, label)
        self.nodes.append(node)
        return node

    def Element(self, nodes, elemShape, label):
        element = FakeElement(nodes, elemShape, label)
        self.elements.append(element)
        return element

    def Set(self, name, **kwargs):
        self.sets[name] = kwargs

    def setElementType(self, regions, elemTypes):
        self.element_types = elemTypes

    def PartFromMesh(self, name, copySets):
        copied = FakePart(self.model, name, self.dimensionality,
                          self.part_type)
        node_map = {}
        for source in self.nodes:
            node_map[source.label] = copied.Node(source.coordinates,
                                                source.label)
        for source in self.elements:
            copied.Element(tuple(node_map[node.label]
                                 for node in source.nodes),
                           source.shape, source.label)
        if copySets:
            copied.sets = dict(self.sets)
        self.model.parts[name] = copied
        return copied

    def deleteElement(self, elements, deleteUnreferencedNodes):
        labels = set(element.label for element in elements)
        self.elements[:] = [element for element in self.elements
                            if element.label not in labels]

    def deleteNode(self, nodes, deleteUnreferencedNodes):
        labels = set(node.label for node in nodes)
        self.nodes[:] = [node for node in self.nodes
                        if node.label not in labels]


class FakeInstance(object):

    def __init__(self, name, part):
        self.name = name
        self.partName = part.name


class FakeAssembly(object):

    def __init__(self):
        self.instances = {}
        self.features = self.instances

    def Instance(self, name, part, dependent):
        instance = FakeInstance(name, part)
        self.instances[name] = instance
        return instance


class FakeModel(object):

    def __init__(self):
        self.parts = {}
        self.rootAssembly = FakeAssembly()

    def Part(self, name, dimensionality, type):
        part = FakePart(self, name, dimensionality, type)
        self.parts[name] = part
        return part


class FakeView(object):

    def fitView(self):
        pass


class FakeViewport(object):

    def __init__(self):
        self.displayedObject = None
        self.view = FakeView()

    def setValues(self, displayedObject):
        self.displayedObject = displayedObject


def install_stubs():
    abaqus = types.ModuleType('abaqus')
    abaqus.mdb = types.SimpleNamespace(models={'Model-1': FakeModel()})
    abaqus.session = types.SimpleNamespace(
        currentViewportName='Viewport: 1',
        viewports={'Viewport: 1': FakeViewport()})
    constants = types.ModuleType('abaqusConstants')
    for name in ('C3D4', 'C3D8R', 'CPS3', 'CPS4R', 'DEFORMABLE_BODY',
                 'EXPLICIT', 'HEX8', 'OFF', 'ON', 'QUAD4', 'S3', 'S4R',
                 'STANDARD', 'TET4', 'THREE_D', 'TRI3',
                 'TWO_D_PLANAR'):
        setattr(constants, name, name)
    mesh_module = types.ModuleType('mesh')
    mesh_module.ElemType = lambda **kwargs: kwargs
    mesh_edit_module = types.ModuleType('meshEdit')
    sys.modules['abaqus'] = abaqus
    sys.modules['abaqusConstants'] = constants
    sys.modules['mesh'] = mesh_module
    sys.modules['meshEdit'] = mesh_edit_module
    return abaqus


class KernelAdapterTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.abaqus = install_stubs()
        if 'transitionMesh_kernel' in sys.modules:
            del sys.modules['transitionMesh_kernel']
        import transitionMesh_kernel
        cls.kernel = transitionMesh_kernel

    def _ensure_local_source(self):
        model = self.abaqus.mdb.models['Model-1']
        if 'LocalSource' in model.parts:
            return model.parts['LocalSource']
        source = model.Part(name='LocalSource', dimensionality='THREE_D',
                            type='DEFORMABLE_BODY')
        nodes = {}
        label = 1
        for j in range(5):
            for i in range(5):
                nodes[(i, j)] = source.Node((float(i), float(j), 0.0),
                                            label)
                label += 1
        element_label = 1
        for j in range(4):
            for i in range(4):
                source.Element(
                    (nodes[(i, j)], nodes[(i + 1, j)],
                     nodes[(i + 1, j + 1)], nodes[(i, j + 1)]),
                    'QUAD4', element_label)
                element_label += 1
        return source

    def _ensure_structured_hex_source(self):
        model = self.abaqus.mdb.models['Model-1']
        if 'StructuredHexSource' in model.parts:
            return model.parts['StructuredHexSource']
        source = model.Part(name='StructuredHexSource',
                            dimensionality='THREE_D',
                            type='DEFORMABLE_BODY')
        nodes = {}
        label = 1
        for k in range(5):
            for j in range(7):
                for i in range(7):
                    nodes[(i, j, k)] = source.Node(
                        (float(i), float(j), float(k)), label)
                    label += 1
        source.cell_elements = {}
        element_label = 1
        for k in range(4):
            for j in range(6):
                for i in range(6):
                    element = source.Element(
                        (nodes[(i, j, k)], nodes[(i + 1, j, k)],
                         nodes[(i + 1, j + 1, k)], nodes[(i, j + 1, k)],
                         nodes[(i, j, k + 1)], nodes[(i + 1, j, k + 1)],
                         nodes[(i + 1, j + 1, k + 1)],
                         nodes[(i, j + 1, k + 1)]),
                        'HEX8', element_label)
                    source.cell_elements[(i, j, k)] = element
                    element_label += 1
        return source

    def test_creates_nodes_elements_sets_and_instance(self):
        result = self.kernel.createTransitionPlate(
            modelName='Model-1', partName='StubPlate',
            width=80.0, height=60.0, nx=8, ny=6,
            transitionCount=2, side1=0, side2=2,
            leftOffset=2, bottomOffset=2,
            overwrite=False, createInstance=True)
        model = self.abaqus.mdb.models['Model-1']
        part = model.parts['StubPlate']
        self.assertEqual(result['nodes'], len(part.nodes))
        self.assertEqual(result['elements'], len(part.elements))
        self.assertIn('TRANSITION_TRIANGLES', part.sets)
        self.assertIn('StubPlate-1', model.rootAssembly.instances)
        self.assertIsNotNone(part.element_types)

    def test_overwrite_replaces_part_and_instance(self):
        first = self.abaqus.mdb.models['Model-1'].parts['StubPlate']
        self.kernel.createTransitionPlate(
            modelName='Model-1', partName='StubPlate',
            width=40.0, height=40.0, nx=4, ny=4,
            transitionCount=2, side1=0, side2=2,
            leftOffset=1, bottomOffset=1,
            overwrite=True, createInstance=True)
        model = self.abaqus.mdb.models['Model-1']
        self.assertIsNot(first, model.parts['StubPlate'])
        self.assertIn('StubPlate-1', model.rootAssembly.instances)

    def test_creates_three_direction_solid(self):
        result = self.kernel.createTransitionSolid(
            modelName='Model-1', partName='StubSolid',
            width=30.0, height=20.0, depth=10.0,
            nx=3, ny=3, nz=2, transitionCount=3,
            face1=0, face2=2, face3=4,
            xMinOffset=1, yMinOffset=1, zMinOffset=1,
            overwrite=False, createInstance=True)
        model = self.abaqus.mdb.models['Model-1']
        part = model.parts['StubSolid']
        self.assertEqual(result['tetrahedra'], len(part.elements))
        self.assertIn('TRANSITION_TETS', part.sets)
        self.assertIn('FACE_XMIN', part.sets)
        self.assertIn('StubSolid-1', model.rootAssembly.instances)

    def test_optional_all_quad_plate_contains_only_quad4(self):
        result = self.kernel.createTransitionPlate(
            modelName='Model-1', partName='AllQuadPlate',
            width=50.0, height=50.0, nx=5, ny=5,
            transitionCount=2, side1=0, side2=2,
            leftOffset=1, bottomOffset=1, allQuad=True,
            overwrite=False, createInstance=False)
        part = self.abaqus.mdb.models['Model-1'].parts['AllQuadPlate']
        self.assertEqual(result['triangles'], 0)
        self.assertTrue(all(element.shape == 'QUAD4'
                            for element in part.elements))
        self.assertIn('ALL_QUADS', part.sets)

    def test_optional_all_hex_solid_contains_only_hex8(self):
        result = self.kernel.createTransitionSolid(
            modelName='Model-1', partName='AllHexSolid',
            width=20.0, height=20.0, depth=20.0,
            nx=3, ny=3, nz=2, transitionCount=3,
            face1=0, face2=2, face3=4,
            xMinOffset=1, yMinOffset=1, zMinOffset=1,
            allHex=True, overwrite=False, createInstance=False)
        part = self.abaqus.mdb.models['Model-1'].parts['AllHexSolid']
        self.assertEqual(result['tetrahedra'], 0)
        self.assertTrue(all(element.shape == 'HEX8'
                            for element in part.elements))
        self.assertIn('ALL_HEXES', part.sets)

    def test_refines_viewport_selected_quad_patch_in_safe_copy(self):
        model = self.abaqus.mdb.models['Model-1']
        source = self._ensure_local_source()
        picked = ObjectArray(source.elements)
        result = self.kernel.refineSelectedRegion(
            modelName='Model-1', sourcePartName='LocalSource',
            newPartName='LocalRefined', localMode=0,
            leftInset=1, rightInset=1, bottomInset=1, topInset=1,
            elements=picked, overwrite=False, createInstance=True)
        refined = model.parts['LocalRefined']
        self.assertEqual(result['mode'], '2D_QUAD_PATCH')
        self.assertIn('LOCAL_INTERFACE_NODES', refined.sets)
        self.assertIn('LOCAL_TRANSITION_TRAPEZOIDS', refined.sets)
        self.assertIn('LocalRefined-1', model.rootAssembly.instances)
        self.assertEqual(len(source.elements), 16)

    def test_refines_selected_tets_with_closure(self):
        model = self.abaqus.mdb.models['Model-1']
        source = model.parts['StubSolid']
        picked = ObjectArray((source.elements[0],))
        result = self.kernel.refineSelectedRegion(
            modelName='Model-1', sourcePartName='StubSolid',
            newPartName='TetRefined', localMode=1,
            elements=picked, overwrite=False, createInstance=False)
        refined = model.parts['TetRefined']
        self.assertEqual(result['mode'], '3D_TET_REGION')
        self.assertIn('LOCAL_FINE_TETS', refined.sets)
        self.assertGreater(result['newMidpointNodes'], 0)

    def test_local_option_rebuilds_complete_all_hex_output(self):
        model = self.abaqus.mdb.models['Model-1']
        source = self._ensure_structured_hex_source()
        picked = ObjectArray(source.cell_elements[(i, j, k)]
                             for k in range(1, 3)
                             for j in range(2, 4)
                             for i in range(2, 4))
        result = self.kernel.refineSelectedRegion(
            modelName='Model-1', sourcePartName='StructuredHexSource',
            newPartName='LocalAllHex', localMode=1, allElements=True,
            elements=picked, overwrite=False, createInstance=False)
        refined = model.parts['LocalAllHex']
        self.assertEqual(result['mode'], '3D_REGULAR_ALL_HEX8_REGION')
        self.assertTrue(all(element.shape == 'HEX8'
                            for element in refined.elements))
        self.assertIn('ALL_HEXES', refined.sets)
        self.assertEqual(result['meshStrategy'], 'REGULAR_MAPPED_SWEEP')

    def test_local_option_rebuilds_complete_all_quad_output(self):
        model = self.abaqus.mdb.models['Model-1']
        source = self._ensure_local_source()
        picked = ObjectArray(source.elements)
        result = self.kernel.refineSelectedRegion(
            modelName='Model-1', sourcePartName='LocalSource',
            newPartName='LocalAllQuad', localMode=0, allElements=True,
            leftInset=1, rightInset=1, bottomInset=1, topInset=1,
            elements=picked, overwrite=False, createInstance=False)
        refined = model.parts['LocalAllQuad']
        self.assertEqual(result['mode'], '2D_ALL_QUAD4_PATCH')
        self.assertTrue(all(element.shape == 'QUAD4'
                            for element in refined.elements))
        self.assertIn('LOCAL_ALL_QUADS', refined.sets)


if __name__ == '__main__':
    unittest.main()
