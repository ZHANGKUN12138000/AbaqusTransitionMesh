# -*- coding: utf-8 -*-
"""Abaqus/CAE 2022 kernel adapter for conforming 2:1 transition meshes."""
from __future__ import division

import math

from abaqus import mdb, session
from abaqusConstants import (C3D4, C3D8R, CPS3, CPS4R, DEFORMABLE_BODY,
                             EXPLICIT, HEX8, OFF, ON, QUAD4, S3, S4R,
                             STANDARD, TET4, THREE_D, TRI3, TWO_D_PLANAR)
import mesh
import meshEdit

from transition_mesh_core import (FACES_3D, SIDES, TransitionMeshError,
                                   MeshData,
                                   convert_surface_mesh_to_quads,
                                   convert_tet_mesh_to_hexes,
                                   create_matching_face_mesh,
                                   create_plate_mesh, create_solid_mesh,
                                   create_regular_matching_face_mesh,
                                   create_regular_plate_mesh,
                                   create_regular_solid_mesh,
                                   extract_four_sided_patch_boundary,
                                   plan_tetra_refinement,
                                   remesh_structured_hex_part_regular,
                                   refine_solid_mesh_to_all_hexes)


SIDE_FROM_ID = {0: 'LEFT', 1: 'RIGHT', 2: 'BOTTOM', 3: 'TOP'}
FACE_FROM_ID = {0: 'XMIN', 1: 'XMAX', 2: 'YMIN', 3: 'YMAX',
                4: 'ZMIN', 5: 'ZMAX'}
SWEEP_FROM_ID = {0: 'AUTO', 1: 'X', 2: 'Y', 3: 'Z'}


def _model(model_name):
    if model_name not in mdb.models:
        raise TransitionMeshError('Model "%s" does not exist.' % model_name)
    return mdb.models[model_name]


def _remove_part_if_needed(model, part_name, overwrite):
    if part_name not in model.parts:
        return
    if not overwrite:
        raise TransitionMeshError(
            'Part "%s" already exists. Enable overwrite or use another name.'
            % part_name)
    assembly = model.rootAssembly
    for instance_name in list(assembly.instances.keys()):
        instance = assembly.instances[instance_name]
        if getattr(instance, 'partName', None) == part_name:
            del assembly.features[instance_name]
    del model.parts[part_name]


def _prepare_part(model, part_name, dimensionality, overwrite):
    _remove_part_if_needed(model, part_name, overwrite)
    return model.Part(name=part_name, dimensionality=dimensionality,
                      type=DEFORMABLE_BODY)


def _safe_set(part, name, nodes=None, elements=None):
    if name in getattr(part, 'sets', {}):
        del part.sets[name]
    if nodes is not None:
        part.Set(name=name, nodes=nodes)
    elif elements is not None:
        part.Set(name=name, elements=elements)


def _make_sets(part, data):
    for name, labels in data.boundary_nodes.items():
        if not labels:
            continue
        prefix = 'EDGE_' if name in SIDES else 'FACE_'
        _safe_set(part, prefix + name,
                  nodes=part.nodes.sequenceFromLabels(labels=labels))
    for set_name, labels in data.element_sets.items():
        if labels:
            _safe_set(part, set_name,
                      elements=part.elements.sequenceFromLabels(labels=labels))
    _safe_set(part, 'ALL_NODES', nodes=part.nodes)
    _safe_set(part, 'ALL_ELEMENTS', elements=part.elements)


def _element_types(element_family, explicit):
    library = EXPLICIT if explicit else STANDARD
    if element_family == 'SHELL':
        return (mesh.ElemType(elemCode=S4R, elemLibrary=library),
                mesh.ElemType(elemCode=S3, elemLibrary=library))
    if element_family == 'PLANE_STRESS':
        return (mesh.ElemType(elemCode=CPS4R, elemLibrary=library),
                mesh.ElemType(elemCode=CPS3, elemLibrary=library))
    if element_family == 'SOLID_TET':
        return (mesh.ElemType(elemCode=C3D4, elemLibrary=library),)
    if element_family == 'SOLID_HEX':
        return (mesh.ElemType(elemCode=C3D8R, elemLibrary=library),)
    raise TransitionMeshError('Unknown element family: %s' % element_family)


def _assign_element_types(part, element_family, explicit, elements=None):
    region_elements = part.elements if elements is None else elements
    if len(region_elements):
        part.setElementType(regions=(region_elements,),
                            elemTypes=_element_types(element_family, explicit))


def _shape_constant(shape):
    if shape == 'QUAD4':
        return QUAD4
    if shape == 'TRI3':
        return TRI3
    if shape == 'TET4':
        return TET4
    if shape == 'HEX8':
        return HEX8
    raise TransitionMeshError('Unsupported orphan element shape: %s' % shape)


def _display(part):
    try:
        viewport = session.viewports[session.currentViewportName]
        viewport.setValues(displayedObject=part)
        viewport.view.fitView()
    except Exception:
        pass


def _create_instance(model, part, create_instance):
    if not create_instance:
        return
    assembly = model.rootAssembly
    instance_name = part.name + '-1'
    if instance_name in assembly.instances:
        del assembly.features[instance_name]
    assembly.Instance(name=instance_name, part=part, dependent=True)


def _build_orphan_part(model, part_name, data, element_family='SHELL',
                       explicit=False, overwrite=False, create_instance=True):
    dimensionality = TWO_D_PLANAR if element_family == 'PLANE_STRESS' else THREE_D
    part = _prepare_part(model, part_name, dimensionality, overwrite)
    node_objects = {}
    for label, coordinates in data.nodes:
        node_objects[label] = part.Node(coordinates=coordinates, label=label)
    for label, shape, connectivity in data.elements:
        nodes = tuple(node_objects[node_label] for node_label in connectivity)
        part.Element(nodes=nodes, elemShape=_shape_constant(shape), label=label)
    _make_sets(part, data)
    _assign_element_types(part, element_family, explicit)
    _create_instance(model, part, create_instance)
    _display(part)
    counts = dict((shape, data.count_shape(shape))
                  for shape in ('QUAD4', 'TRI3', 'TET4', 'HEX8')
                  if data.count_shape(shape))
    print('Created %s: %d nodes, %d elements, conforming 2:1 interface.' %
          (part_name, len(data.nodes), len(data.elements)))
    result = {'partName': part_name, 'nodes': len(data.nodes),
              'elements': len(data.elements)}
    result.update(dict((shape.lower(), count)
                       for shape, count in counts.items()))
    # Backward-compatible keys used by v1 scripts.
    result['quads'] = data.count_shape('QUAD4')
    result['triangles'] = data.count_shape('TRI3')
    result['tetrahedra'] = data.count_shape('TET4')
    result['hexahedra'] = data.count_shape('HEX8')
    if data.metadata.get('mesh_strategy'):
        result['meshStrategy'] = data.metadata['mesh_strategy']
    if data.metadata.get('sweep_axis'):
        result['sweepAxis'] = data.metadata['sweep_axis']
    quality = data.metadata.get('quality_report')
    if quality:
        result['minimumScaledJacobian'] = \
            quality['minimum_scaled_jacobian']
        result['maximumEdgeAspectRatio'] = \
            quality['maximum_edge_aspect_ratio']
    return result


def _selected_names(count, values, mapping, kind):
    count = int(count)
    if count not in (2, 3):
        raise TransitionMeshError('%s count must be 2 or 3.' % kind)
    identifiers = [int(values[0]), int(values[1])]
    if count == 3:
        identifiers.append(int(values[2]))
    try:
        names = [mapping[value] for value in identifiers]
    except KeyError:
        raise TransitionMeshError('%s selection is invalid.' % kind)
    if len(set(names)) != len(names):
        raise TransitionMeshError('%s selections must be different.' % kind)
    return names


def createTransitionPlate(modelName='Model-1', partName='TransitionPlate2D',
                          width=100.0, height=60.0, nx=10, ny=6,
                          transitionCount=2,
                          side1=0, side2=2, side3=1,
                          leftOffset=2, rightOffset=2,
                          bottomOffset=2, topOffset=2,
                          allQuad=False,
                          minScaledJacobian=0.25,
                          maxAspectRatio=5.0,
                          elementFamily=0, explicit=False,
                          overwrite=False, createInstance=True):
    """GUI command: create a two- or three-side 2-D transition plate."""
    sides = _selected_names(transitionCount, (side1, side2, side3),
                            SIDE_FROM_ID, 'Side')
    offsets = {'LEFT': int(leftOffset), 'RIGHT': int(rightOffset),
               'BOTTOM': int(bottomOffset), 'TOP': int(topOffset)}
    family = 'SHELL' if int(elementFamily) == 0 else 'PLANE_STRESS'
    if bool(allQuad):
        data = create_regular_plate_mesh(
            width=width, height=height, nx=int(nx), ny=int(ny),
            transition_sides=sides, offsets=offsets,
            min_scaled_jacobian=float(minScaledJacobian),
            max_aspect_ratio=float(maxAspectRatio))
    else:
        data = create_plate_mesh(
            width=width, height=height, nx=int(nx), ny=int(ny),
            transition_sides=sides, offsets=offsets)
    return _build_orphan_part(_model(modelName), partName, data,
                              element_family=family,
                              explicit=bool(explicit),
                              overwrite=bool(overwrite),
                              create_instance=bool(createInstance))


def createTransitionSolid(modelName='Model-1', partName='TransitionSolid3D',
                          width=100.0, height=60.0, depth=40.0,
                          nx=8, ny=6, nz=4, transitionCount=3,
                          face1=0, face2=2, face3=4,
                          xMinOffset=2, xMaxOffset=2,
                          yMinOffset=2, yMaxOffset=2,
                          zMinOffset=1, zMaxOffset=1,
                          allHex=False,
                          sweepAxis=0,
                          minScaledJacobian=0.20,
                          maxAspectRatio=8.0,
                          explicit=False, overwrite=False,
                          createInstance=True):
    """GUI command: create a real 3-D transition in any two or three faces."""
    faces = _selected_names(transitionCount, (face1, face2, face3),
                            FACE_FROM_ID, 'Face')
    offsets = {'XMIN': int(xMinOffset), 'XMAX': int(xMaxOffset),
               'YMIN': int(yMinOffset), 'YMAX': int(yMaxOffset),
               'ZMIN': int(zMinOffset), 'ZMAX': int(zMaxOffset)}
    if bool(allHex):
        if int(sweepAxis) not in SWEEP_FROM_ID:
            raise TransitionMeshError('Sweep-axis selection is invalid.')
        data = create_regular_solid_mesh(
            width=width, height=height, depth=depth,
            nx=int(nx), ny=int(ny), nz=int(nz),
            transition_faces=faces, offsets=offsets,
            sweep_axis=SWEEP_FROM_ID[int(sweepAxis)],
            min_scaled_jacobian=float(minScaledJacobian),
            max_aspect_ratio=float(maxAspectRatio))
        family = 'SOLID_HEX'
    else:
        data = create_solid_mesh(width=width, height=height, depth=depth,
                                 nx=int(nx), ny=int(ny), nz=int(nz),
                                 transition_faces=faces, offsets=offsets)
        family = 'SOLID_TET'
    return _build_orphan_part(_model(modelName), partName, data,
                              element_family=family,
                              explicit=bool(explicit),
                              overwrite=bool(overwrite),
                              create_instance=bool(createInstance))


def _dot(a, b):
    return sum(a[k] * b[k] for k in range(3))


def _sub(a, b):
    return tuple(a[k] - b[k] for k in range(3))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _norm(a):
    return math.sqrt(_dot(a, a))


def _distance(a, b):
    return _norm(_sub(a, b))


def _ordered_edge_nodes(part, edge_index, start_vertex, end_vertex,
                        tolerance=1.0e-7):
    edge = part.edges[edge_index]
    start = tuple(part.vertices[start_vertex].pointOn[0])
    end = tuple(part.vertices[end_vertex].pointOn[0])
    direction = _sub(end, start)
    length2 = _dot(direction, direction)
    if length2 <= 0.0:
        raise TransitionMeshError('A selected face edge has zero length.')
    nodes = list(edge.getNodes())
    if len(nodes) < 2:
        raise TransitionMeshError(
            'Every selected face edge must already contain at least two mesh nodes.')
    coordinates = [tuple(node.coordinates) for node in nodes]
    coordinates.sort(key=lambda point: _dot(_sub(point, start), direction) /
                     length2)
    scale = max(1.0, math.sqrt(length2))
    if (_distance(coordinates[0], start) > tolerance * scale or
            _distance(coordinates[-1], end) > tolerance * scale):
        coordinates.reverse()
    if (_distance(coordinates[0], start) > tolerance * scale or
            _distance(coordinates[-1], end) > tolerance * scale):
        raise TransitionMeshError(
            'Mesh nodes on a selected face edge do not include its endpoints.')
    return coordinates


def _face_boundary_chains(part, face, tolerance=1.0e-7):
    edge_indices = tuple(face.getEdges())
    if len(edge_indices) != 4:
        raise TransitionMeshError(
            'Matching mode requires one four-sided geometric face.')
    edge_vertices = {}
    adjacency = {}
    for edge_index in edge_indices:
        vertices = tuple(part.edges[edge_index].getVertices())
        if len(vertices) != 2:
            raise TransitionMeshError('Closed or degenerate face edges are unsupported.')
        edge_vertices[edge_index] = vertices
        for vertex in vertices:
            adjacency.setdefault(vertex, []).append(edge_index)
    if len(adjacency) != 4 or any(len(value) != 2
                                  for value in adjacency.values()):
        raise TransitionMeshError(
            'The selected face must have four distinct corner vertices.')
    start = min(adjacency.keys())
    current = start
    previous_edge = None
    cycle_vertices = [start]
    cycle_edges = []
    for _ in range(4):
        candidates = [value for value in adjacency[current]
                      if value != previous_edge]
        if not candidates:
            raise TransitionMeshError('Could not order the selected face boundary.')
        edge_index = min(candidates) if previous_edge is None else candidates[0]
        v0, v1 = edge_vertices[edge_index]
        next_vertex = v1 if v0 == current else v0
        cycle_edges.append(edge_index)
        cycle_vertices.append(next_vertex)
        previous_edge = edge_index
        current = next_vertex
    if current != start or len(set(cycle_edges)) != 4:
        raise TransitionMeshError('The selected face boundary is not a four-edge loop.')
    curves = []
    for index in range(4):
        curves.append(_ordered_edge_nodes(part, cycle_edges[index],
                                          cycle_vertices[index],
                                          cycle_vertices[index + 1],
                                          tolerance))
    all_points = []
    for curve in curves:
        all_points.extend(curve)
    p0 = tuple(part.vertices[cycle_vertices[0]].pointOn[0])
    p1 = tuple(part.vertices[cycle_vertices[1]].pointOn[0])
    p3 = tuple(part.vertices[cycle_vertices[3]].pointOn[0])
    normal = _cross(_sub(p1, p0), _sub(p3, p0))
    normal_length = _norm(normal)
    if normal_length <= tolerance:
        raise TransitionMeshError('The selected face corners are degenerate.')
    scale = max(1.0, max(_distance(point, p0) for point in all_points))
    for point in all_points:
        plane_distance = abs(_dot(_sub(point, p0), normal)) / normal_length
        if plane_distance > tolerance * scale:
            raise TransitionMeshError('Matching mode requires a planar face boundary.')
    return curves[0], curves[1], list(reversed(curves[2])), \
        list(reversed(curves[3]))


def _as_selection(values, noun):
    if values is None:
        raise TransitionMeshError('Pick %s in the viewport.' % noun)
    try:
        sequence = list(values)
    except TypeError:
        sequence = [values]
    if not sequence:
        raise TransitionMeshError('Pick %s in the viewport.' % noun)
    return sequence


def createMatchingFaceMesh(modelName='Model-1', sourcePartName='Part-1',
                           newPartName='MatchedTransitionFace',
                           fineI0=2, fineI1=4, fineJ0=2, fineJ1=4,
                           faces=None, explicit=False, overwrite=False,
                           createInstance=True):
    """Legacy command: copy a meshed geometric face boundary."""
    model = _model(modelName)
    if sourcePartName not in model.parts:
        raise TransitionMeshError('Source part "%s" does not exist.' % sourcePartName)
    picked = _as_selection(faces, 'one face')
    if len(picked) != 1:
        raise TransitionMeshError('Pick exactly one face.')
    bottom, right, top, left = _face_boundary_chains(
        model.parts[sourcePartName], picked[0])
    data = create_matching_face_mesh(
        bottom, right, top, left, int(fineI0), int(fineI1),
        int(fineJ0), int(fineJ1))
    result = _build_orphan_part(model, newPartName, data,
                                element_family='SHELL',
                                explicit=bool(explicit),
                                overwrite=bool(overwrite),
                                create_instance=bool(createInstance))
    result['matchedSourcePart'] = sourcePartName
    return result


def _connectivity_labels(element):
    return tuple(node.label for node in element.getNodes())


def _copy_mesh_part(model, source_part, new_name, overwrite):
    if new_name == source_part.name:
        raise TransitionMeshError('The output part name must differ from the source part.')
    _remove_part_if_needed(model, new_name, overwrite)
    return source_part.PartFromMesh(name=new_name, copySets=True)


def _next_label(objects):
    labels = [item.label for item in objects]
    return max(labels) + 1 if labels else 1


def _part_node_map(part):
    return dict((node.label, node) for node in part.nodes)


def _surface_mesh_data_from_part(part):
    """Capture a TRI3/QUAD4 orphan part before whole-output quadification."""
    nodes = [(node.label, tuple(node.coordinates)) for node in part.nodes]
    logical = dict(nodes)
    elements = []
    for element in part.elements:
        connectivity = _connectivity_labels(element)
        if len(connectivity) == 3:
            shape = 'TRI3'
        elif len(connectivity) == 4:
            shape = 'QUAD4'
        else:
            raise TransitionMeshError(
                'All-quad local output requires a TRI3/QUAD4 surface part.')
        elements.append((element.label, shape, connectivity))
    element_sets = {}
    for name in getattr(part, 'sets', {}).keys():
        if not name.startswith('LOCAL_'):
            continue
        region = part.sets[name]
        if isinstance(region, dict):
            region_elements = region.get('elements')
        else:
            region_elements = getattr(region, 'elements', None)
        if region_elements is not None and len(region_elements):
            element_sets[name] = tuple(element.label
                                       for element in region_elements)
    return MeshData(nodes, elements, {}, logical,
                    {'dimension': '2D', 'mode': 'LOCAL_ALL_QUAD4',
                     'ratio': '2:1'}, element_sets)


def _refine_quad_patch(part, selected_labels, left_inset, right_inset,
                       bottom_inset, top_inset, element_family, explicit,
                       regular_all_quad=False,
                       min_scaled_jacobian=0.20,
                       max_aspect_ratio=8.0):
    selected = part.elements.sequenceFromLabels(labels=tuple(selected_labels))
    connectivities = [_connectivity_labels(element) for element in selected]
    coordinates = dict((node.label, tuple(node.coordinates)) for node in part.nodes)
    chains = extract_four_sided_patch_boundary(connectivities, coordinates)
    chain0, chain1, chain2, chain3 = chains
    bottom_labels = chain0
    right_labels = chain1
    top_labels = tuple(reversed(chain2))
    left_labels = tuple(reversed(chain3))
    bottom = [coordinates[label] for label in bottom_labels]
    right = [coordinates[label] for label in right_labels]
    top = [coordinates[label] for label in top_labels]
    left = [coordinates[label] for label in left_labels]
    nx = len(bottom) - 1
    ny = len(left) - 1
    generator = (create_regular_matching_face_mesh if regular_all_quad
                 else create_matching_face_mesh)
    arguments = {}
    if regular_all_quad:
        arguments['min_scaled_jacobian'] = float(min_scaled_jacobian)
        arguments['max_aspect_ratio'] = float(max_aspect_ratio)
    data = generator(bottom, right, top, left,
                     int(left_inset), nx - int(right_inset),
                     int(bottom_inset), ny - int(top_inset), **arguments)
    source_boundary = {'BOTTOM': bottom_labels, 'RIGHT': right_labels,
                       'TOP': top_labels, 'LEFT': left_labels}
    generated_to_existing = {}
    for side in SIDES:
        for generated, existing in zip(data.boundary_nodes[side],
                                       source_boundary[side]):
            previous = generated_to_existing.get(generated)
            if previous is not None and previous != existing:
                raise TransitionMeshError('Patch corner mapping is inconsistent.')
            generated_to_existing[generated] = existing

    part.deleteElement(elements=selected, deleteUnreferencedNodes=OFF)
    old_patch_nodes = set(label for conn in connectivities for label in conn)
    boundary_nodes = set(label for chain in chains for label in chain)
    internal_old = old_patch_nodes - boundary_nodes
    if internal_old and hasattr(part, 'deleteNode'):
        old_nodes = part.nodes.sequenceFromLabels(labels=tuple(internal_old))
        if len(old_nodes):
            part.deleteNode(nodes=old_nodes, deleteUnreferencedNodes=OFF)
    node_map = _part_node_map(part)
    next_node_label = _next_label(part.nodes)
    actual_by_generated = {}
    for generated, point in data.nodes:
        if generated in generated_to_existing:
            actual_by_generated[generated] = generated_to_existing[generated]
        else:
            node = part.Node(coordinates=point, label=next_node_label)
            node_map[next_node_label] = node
            actual_by_generated[generated] = next_node_label
            next_node_label += 1
    next_element_label = _next_label(part.elements)
    actual_element_by_generated = {}
    new_elements = []
    for generated, shape, connectivity in data.elements:
        actual_connectivity = tuple(actual_by_generated[label]
                                    for label in connectivity)
        element = part.Element(
            nodes=tuple(node_map[label] for label in actual_connectivity),
            elemShape=_shape_constant(shape), label=next_element_label)
        actual_element_by_generated[generated] = next_element_label
        new_elements.append(element)
        next_element_label += 1
    _assign_element_types(part, element_family, explicit, new_elements)
    _safe_set(part, 'LOCAL_REFINED_ELEMENTS', elements=tuple(new_elements))
    for name, generated_labels in data.element_sets.items():
        actual_labels = tuple(actual_element_by_generated[label]
                              for label in generated_labels)
        _safe_set(part, 'LOCAL_' + name,
                  elements=part.elements.sequenceFromLabels(labels=actual_labels))
    _safe_set(part, 'LOCAL_INTERFACE_NODES',
              nodes=part.nodes.sequenceFromLabels(
                  labels=tuple(sorted(boundary_nodes))))
    return {'newElements': len(new_elements),
            'interfaceNodes': len(boundary_nodes),
            'meshStrategy': data.metadata.get('mesh_strategy',
                                              'MIXED_ROBUST'),
            'minimumScaledJacobian': data.metadata.get(
                'quality_report', {}).get('minimum_scaled_jacobian'),
            'maximumEdgeAspectRatio': data.metadata.get(
                'quality_report', {}).get('maximum_edge_aspect_ratio'),
            'transitionTrapezoids': len(
                data.element_sets.get('TRANSITION_TRAPEZOIDS', ())),
            'transitionTriangles': (
                len(data.element_sets.get('TRANSITION_TRIANGLES', ())) +
                len(data.element_sets.get('CORNER_TRANSITION_TRIANGLES', ())))}


def _refine_tet_region(part, selected_labels, explicit):
    coordinates = dict((node.label, tuple(node.coordinates)) for node in part.nodes)
    connectivities = [(element.label, _connectivity_labels(element))
                      for element in part.elements]
    plan = plan_tetra_refinement(coordinates, connectivities, selected_labels)
    affected = part.elements.sequenceFromLabels(
        labels=plan['affected_element_labels'])
    part.deleteElement(elements=affected, deleteUnreferencedNodes=OFF)
    node_map = _part_node_map(part)
    for label, point in sorted(plan['new_nodes'].items()):
        node_map[label] = part.Node(coordinates=point, label=label)
    next_element_label = _next_label(part.elements)
    selected = set(plan['selected_element_labels'])
    fine_labels = []
    closure_labels = []
    new_elements = []
    for source in sorted(plan['replacements'].keys()):
        for connectivity in plan['replacements'][source]:
            element = part.Element(
                nodes=tuple(node_map[label] for label in connectivity),
                elemShape=TET4, label=next_element_label)
            new_elements.append(element)
            if source in selected:
                fine_labels.append(next_element_label)
            else:
                closure_labels.append(next_element_label)
            next_element_label += 1
    _assign_element_types(part, 'SOLID_TET', explicit, new_elements)
    _safe_set(part, 'LOCAL_REFINED_ELEMENTS', elements=tuple(new_elements))
    if fine_labels:
        _safe_set(part, 'LOCAL_FINE_TETS',
                  elements=part.elements.sequenceFromLabels(labels=tuple(fine_labels)))
    if closure_labels:
        _safe_set(part, 'LOCAL_CLOSURE_TETS',
                  elements=part.elements.sequenceFromLabels(
                      labels=tuple(closure_labels)))
    new_node_labels = tuple(sorted(plan['new_nodes'].keys()))
    if new_node_labels:
        _safe_set(part, 'LOCAL_BISECTION_NODES',
                  nodes=part.nodes.sequenceFromLabels(labels=new_node_labels))
    return {'newElements': len(new_elements),
            'selectedTets': len(selected),
            'closureSourceTets': len(plan['affected_element_labels']) - len(selected),
            'newMidpointNodes': len(new_node_labels)}


def refineSelectedRegion(modelName='Model-1', sourcePartName='Part-1',
                         newPartName='LocallyRefinedPart', localMode=0,
                         leftInset=1, rightInset=1,
                         bottomInset=1, topInset=1,
                         allElements=False,
                         sweepAxis=0,
                         minScaledJacobian=0.20,
                         maxAspectRatio=8.0,
                         elementFamily=0, elements=None,
                         explicit=False, overwrite=False,
                         createInstance=True):
    """Copy a meshed part, refine picked elements, and share interface nodes."""
    model = _model(modelName)
    if sourcePartName not in model.parts:
        raise TransitionMeshError('Source part "%s" does not exist.' % sourcePartName)
    picked = _as_selection(elements, 'one or more elements')
    selected_labels = tuple(element.label for element in picked)
    source_part = model.parts[sourcePartName]

    if int(localMode) == 1 and bool(allElements):
        if int(sweepAxis) not in SWEEP_FROM_ID:
            raise TransitionMeshError('Sweep-axis selection is invalid.')
        coordinates = dict((node.label, tuple(node.coordinates))
                           for node in source_part.nodes)
        source_elements = [(element.label,
                            _connectivity_labels(element))
                           for element in source_part.elements]
        data = remesh_structured_hex_part_regular(
            coordinates, source_elements, selected_labels,
            sweep_axis=SWEEP_FROM_ID[int(sweepAxis)],
            min_scaled_jacobian=float(minScaledJacobian),
            max_aspect_ratio=float(maxAspectRatio))
        result = _build_orphan_part(
            model, newPartName, data, element_family='SOLID_HEX',
            explicit=bool(explicit), overwrite=bool(overwrite),
            create_instance=bool(createInstance))
        result['mode'] = '3D_REGULAR_ALL_HEX8_REGION'
        result['sourcePartName'] = sourcePartName
        result['sourceShape'] = data.metadata.get('source_shape')
        result['selectedSourceElements'] = \
            data.metadata.get('selected_source_elements', 0)
        result['closureSourceElements'] = \
            data.metadata.get('closure_source_elements', 0)
        return result

    new_part = _copy_mesh_part(model, source_part, newPartName, bool(overwrite))
    try:
        if int(localMode) == 0:
            family = 'SHELL' if int(elementFamily) == 0 else 'PLANE_STRESS'
            details = _refine_quad_patch(
                new_part, selected_labels, leftInset, rightInset,
                bottomInset, topInset, family, bool(explicit),
                regular_all_quad=bool(allElements),
                min_scaled_jacobian=float(minScaledJacobian),
                max_aspect_ratio=float(maxAspectRatio))
            details['mode'] = ('2D_ALL_QUAD4_PATCH' if bool(allElements)
                               else '2D_QUAD_PATCH')
            if bool(allElements):
                details['allQuadrilateral'] = True
        elif int(localMode) == 1:
            details = _refine_tet_region(new_part, selected_labels,
                                         bool(explicit))
            details['mode'] = '3D_TET_REGION'
        else:
            raise TransitionMeshError('Unknown local refinement mode.')
    except Exception:
        # The source is never modified.  Remove the incomplete output copy so
        # a corrected second attempt can use the same name.
        if newPartName in model.parts:
            del model.parts[newPartName]
        raise
    _create_instance(model, new_part, bool(createInstance))
    _display(new_part)
    details['partName'] = newPartName
    details['sourcePartName'] = sourcePartName
    details['totalNodes'] = len(new_part.nodes)
    details['totalElements'] = len(new_part.elements)
    print('Created locally refined mesh part %s from %s.' %
          (newPartName, sourcePartName))
    return details
