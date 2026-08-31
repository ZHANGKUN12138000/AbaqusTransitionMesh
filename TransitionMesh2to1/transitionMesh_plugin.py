# -*- coding: utf-8 -*-
"""Registration entry point.  Abaqus loads files ending in _plugin.py."""
from abaqusGui import getAFXApp

from transitionMesh_forms import (LocalRefineProcedure, MatchingFaceProcedure,
                                  TransitionPlateForm, TransitionSolidForm)


toolset = getAFXApp().getAFXMainWindow().getPluginToolset()
kernel_init = 'import transitionMesh_kernel'

toolset.registerGuiMenuButton(
    buttonText='2:1 Transition Mesh|Create 2-D regular transition plate...',
    object=TransitionPlateForm(toolset),
    kernelInitString=kernel_init,
    version='3.0.0',
    author='OpenAI',
    description='Create a 2-D plate with robust mixed topology or regular '
                'mapped all-QUAD4 2:1 transition templates.')

toolset.registerGuiMenuButton(
    buttonText='2:1 Transition Mesh|Create 3-D regular transition solid...',
    object=TransitionSolidForm(toolset),
    kernelInitString=kernel_init,
    version='3.0.0',
    author='OpenAI',
    description='Create a conforming TET4 solid or a regular mapped/swept '
                'all-HEX8 solid in two or three directions.')

toolset.registerGuiMenuButton(
    buttonText='2:1 Transition Mesh|Refine selected mesh region...',
    object=LocalRefineProcedure(toolset),
    kernelInitString=kernel_init,
    version='3.0.0',
    author='OpenAI',
    description='Copy a meshed part and regularly refine a selected mapped '
                'QUAD4 patch or structured HEX8 brick region.')

toolset.registerGuiMenuButton(
    buttonText='2:1 Transition Mesh|Legacy: match meshed face boundary...',
    object=MatchingFaceProcedure(toolset),
    kernelInitString=kernel_init,
    version='3.0.0',
    author='OpenAI',
    description='Create a locally refined orphan shell mesh whose boundary '
                'nodes exactly match a meshed four-sided planar face.')
