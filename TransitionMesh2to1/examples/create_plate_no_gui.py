# -*- coding: utf-8 -*-
"""Run from Abaqus/CAE: File -> Run Script (plug-in must be installed)."""
import transitionMesh_kernel


transitionMesh_kernel.createTransitionPlate(
    modelName='Model-1',
    partName='TransitionPlate2DExample',
    width=120.0,
    height=80.0,
    nx=12,
    ny=8,
    transitionCount=3,
    side1=0,       # LEFT
    side2=1,       # RIGHT
    side3=2,       # BOTTOM
    leftOffset=2,
    rightOffset=2,
    bottomOffset=2,
    topOffset=1,   # ignored because TOP is not selected
    allQuad=True,      # regular mapped all-QUAD4 output; no centroid fans
    minScaledJacobian=0.25,
    maxAspectRatio=5.0,
    elementFamily=0,   # shell: S4R in all-quad mode
    explicit=False,
    overwrite=True,
    createInstance=True)
