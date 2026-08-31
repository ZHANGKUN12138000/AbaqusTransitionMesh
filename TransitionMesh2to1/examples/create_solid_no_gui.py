# -*- coding: utf-8 -*-
"""Run from Abaqus/CAE: File -> Run Script (plug-in must be installed)."""
import transitionMesh_kernel


transitionMesh_kernel.createTransitionSolid(
    modelName='Model-1',
    partName='TransitionSolid3DExample',
    width=120.0,
    height=80.0,
    depth=50.0,
    nx=8,
    ny=6,
    nz=5,
    transitionCount=3,
    face1=0,       # XMIN
    face2=2,       # YMIN
    face3=4,       # ZMIN
    xMinOffset=2,
    xMaxOffset=2,  # ignored because XMAX is not selected
    yMinOffset=2,
    yMaxOffset=2,  # ignored because YMAX is not selected
    zMinOffset=1,
    zMaxOffset=1,  # ignored because ZMAX is not selected
    allHex=True,   # regular mapped/swept all-HEX8 / C3D8R output
    sweepAxis=0,   # AUTO
    minScaledJacobian=0.20,
    maxAspectRatio=8.0,
    explicit=False,
    overwrite=True,
    createInstance=True)
