# -*- coding: utf-8 -*-
"""Normal-Python helper: export a three-direction example as legacy VTK."""
from __future__ import division

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from transition_mesh_core import create_regular_solid_mesh


def main():
    data = create_regular_solid_mesh(
        120.0, 80.0, 50.0, 8, 6, 5,
        ('XMIN', 'YMIN', 'ZMIN'),
        {'XMIN': 2, 'YMIN': 2, 'ZMIN': 1})
    nodes = sorted(data.nodes)
    index_by_label = dict((label, index)
                          for index, (label, _) in enumerate(nodes))
    path = os.path.join(HERE, 'transition_solid_preview.vtk')
    lines = ['# vtk DataFile Version 2.0',
             'Conforming 2-to-1 transition solid', 'ASCII',
             'DATASET UNSTRUCTURED_GRID',
             'POINTS %d float' % len(nodes)]
    lines.extend('%.12g %.12g %.12g' % point for _, point in nodes)
    lines.append('CELLS %d %d' % (len(data.elements),
                                  9 * len(data.elements)))
    for _, _, connectivity in data.elements:
        lines.append('8 ' + ' '.join(str(index_by_label[label])
                                    for label in connectivity))
    lines.append('CELL_TYPES %d' % len(data.elements))
    lines.extend('12' for _ in data.elements)  # VTK_HEXAHEDRON
    role = {}
    for value, name in enumerate(('SOURCE_COARSE_QUADS',
                                  'SOURCE_TRANSITION_QUADS',
                                  'SOURCE_FINE_QUADS')):
        for label in data.element_sets.get(name, ()):
            role[label] = value
    lines.extend(['CELL_DATA %d' % len(data.elements),
                  'SCALARS mesh_region int 1', 'LOOKUP_TABLE default'])
    lines.extend(str(role.get(label, -1))
                 for label, _, _ in data.elements)
    with open(path, 'w') as stream:
        stream.write('\n'.join(lines))
    print(path)


if __name__ == '__main__':
    main()
