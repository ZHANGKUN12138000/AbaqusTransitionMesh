# -*- coding: utf-8 -*-
"""Normal-Python preview helper; writes transition_mesh_preview.svg."""
from __future__ import division

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from transition_mesh_core import create_regular_plate_mesh


def main():
    data = create_regular_plate_mesh(
        width=120.0, height=80.0, nx=12, ny=8,
        transition_sides=('LEFT', 'RIGHT', 'BOTTOM'),
        offsets={'LEFT': 2, 'RIGHT': 2, 'BOTTOM': 2})
    points = dict(data.nodes)
    template_quads = set(
        data.element_sets.get('REGULAR_TEMPLATE_QUADS', ()))
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="640" '
        'viewBox="-3 -83 126 86">',
        '<rect x="-3" y="-83" width="126" height="86" fill="white"/>',
        '<g transform="scale(1,-1)" fill="none" stroke="#1f2937" '
        'stroke-width="0.22">']
    for label, shape, connectivity in data.elements:
        if label in template_quads:
            color = '#fde68a'
        elif label in data.element_sets.get('FINE_QUADS', ()):
            color = '#dbeafe'
        else:
            color = '#e5e7eb'
        coords = ' '.join('%.8g,%.8g' %
                          (points[label][0], points[label][1])
                          for label in connectivity)
        lines.append('<polygon points="%s" fill="%s"/>' % (coords, color))
    lines.extend(['</g>', '</svg>'])
    path = os.path.join(HERE, 'transition_mesh_preview.svg')
    with open(path, 'w') as stream:
        stream.write('\n'.join(lines))
    print(path)


if __name__ == '__main__':
    main()
