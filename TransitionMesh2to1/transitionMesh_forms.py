# -*- coding: utf-8 -*-
"""GUI forms and viewport procedures for Abaqus/CAE 2022."""
from abaqusGui import *

from transitionMeshDB import (LocalRefineDB, MatchingFaceDB,
                              TransitionPlateDB, TransitionSolidDB)


class TransitionPlateForm(AFXForm):

    def __init__(self, owner):
        AFXForm.__init__(self, owner)
        self.cmd = AFXGuiCommand(self, 'createTransitionPlate',
                                 'transitionMesh_kernel')
        self.modelNameKw = AFXStringKeyword(self.cmd, 'modelName', True,
                                            'Model-1')
        self.partNameKw = AFXStringKeyword(self.cmd, 'partName', True,
                                           'TransitionPlate2D')
        self.widthKw = AFXFloatKeyword(self.cmd, 'width', True, 100.0)
        self.heightKw = AFXFloatKeyword(self.cmd, 'height', True, 60.0)
        self.nxKw = AFXIntKeyword(self.cmd, 'nx', True, 10)
        self.nyKw = AFXIntKeyword(self.cmd, 'ny', True, 6)
        self.transitionCountKw = AFXIntKeyword(
            self.cmd, 'transitionCount', True, 2, evalExpression=False)
        self.side1Kw = AFXIntKeyword(self.cmd, 'side1', True, 0,
                                     evalExpression=False)
        self.side2Kw = AFXIntKeyword(self.cmd, 'side2', True, 2,
                                     evalExpression=False)
        self.side3Kw = AFXIntKeyword(self.cmd, 'side3', True, 1,
                                     evalExpression=False)
        self.leftOffsetKw = AFXIntKeyword(self.cmd, 'leftOffset', True, 2)
        self.rightOffsetKw = AFXIntKeyword(self.cmd, 'rightOffset', True, 2)
        self.bottomOffsetKw = AFXIntKeyword(self.cmd, 'bottomOffset', True, 2)
        self.topOffsetKw = AFXIntKeyword(self.cmd, 'topOffset', True, 2)
        self.allQuadKw = AFXBoolKeyword(
            self.cmd, 'allQuad', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.minScaledJacobianKw = AFXFloatKeyword(
            self.cmd, 'minScaledJacobian', True, 0.25)
        self.maxAspectRatioKw = AFXFloatKeyword(
            self.cmd, 'maxAspectRatio', True, 5.0)
        self.elementFamilyKw = AFXIntKeyword(
            self.cmd, 'elementFamily', True, 0, evalExpression=False)
        self.explicitKw = AFXBoolKeyword(
            self.cmd, 'explicit', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.overwriteKw = AFXBoolKeyword(
            self.cmd, 'overwrite', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.createInstanceKw = AFXBoolKeyword(
            self.cmd, 'createInstance', AFXBoolKeyword.TRUE_FALSE, True, True)

    def getFirstDialog(self):
        self.cmd.setKeywordValuesToDefaults()
        return TransitionPlateDB(self)


class TransitionSolidForm(AFXForm):

    def __init__(self, owner):
        AFXForm.__init__(self, owner)
        self.cmd = AFXGuiCommand(self, 'createTransitionSolid',
                                 'transitionMesh_kernel')
        self.modelNameKw = AFXStringKeyword(self.cmd, 'modelName', True,
                                            'Model-1')
        self.partNameKw = AFXStringKeyword(self.cmd, 'partName', True,
                                           'TransitionSolid3D')
        self.widthKw = AFXFloatKeyword(self.cmd, 'width', True, 100.0)
        self.heightKw = AFXFloatKeyword(self.cmd, 'height', True, 60.0)
        self.depthKw = AFXFloatKeyword(self.cmd, 'depth', True, 40.0)
        self.nxKw = AFXIntKeyword(self.cmd, 'nx', True, 8)
        self.nyKw = AFXIntKeyword(self.cmd, 'ny', True, 6)
        self.nzKw = AFXIntKeyword(self.cmd, 'nz', True, 4)
        self.transitionCountKw = AFXIntKeyword(
            self.cmd, 'transitionCount', True, 3, evalExpression=False)
        self.face1Kw = AFXIntKeyword(self.cmd, 'face1', True, 0,
                                     evalExpression=False)
        self.face2Kw = AFXIntKeyword(self.cmd, 'face2', True, 2,
                                     evalExpression=False)
        self.face3Kw = AFXIntKeyword(self.cmd, 'face3', True, 4,
                                     evalExpression=False)
        self.xMinOffsetKw = AFXIntKeyword(self.cmd, 'xMinOffset', True, 2)
        self.xMaxOffsetKw = AFXIntKeyword(self.cmd, 'xMaxOffset', True, 2)
        self.yMinOffsetKw = AFXIntKeyword(self.cmd, 'yMinOffset', True, 2)
        self.yMaxOffsetKw = AFXIntKeyword(self.cmd, 'yMaxOffset', True, 2)
        self.zMinOffsetKw = AFXIntKeyword(self.cmd, 'zMinOffset', True, 1)
        self.zMaxOffsetKw = AFXIntKeyword(self.cmd, 'zMaxOffset', True, 1)
        self.allHexKw = AFXBoolKeyword(
            self.cmd, 'allHex', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.sweepAxisKw = AFXIntKeyword(
            self.cmd, 'sweepAxis', True, 0, evalExpression=False)
        self.minScaledJacobianKw = AFXFloatKeyword(
            self.cmd, 'minScaledJacobian', True, 0.20)
        self.maxAspectRatioKw = AFXFloatKeyword(
            self.cmd, 'maxAspectRatio', True, 8.0)
        self.explicitKw = AFXBoolKeyword(
            self.cmd, 'explicit', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.overwriteKw = AFXBoolKeyword(
            self.cmd, 'overwrite', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.createInstanceKw = AFXBoolKeyword(
            self.cmd, 'createInstance', AFXBoolKeyword.TRUE_FALSE, True, True)

    def getFirstDialog(self):
        self.cmd.setKeywordValuesToDefaults()
        return TransitionSolidDB(self)


class LocalRefineProcedure(AFXProcedure):

    def __init__(self, owner):
        AFXProcedure.__init__(self, owner)
        self.cmd = AFXGuiCommand(self, 'refineSelectedRegion',
                                 'transitionMesh_kernel')
        self.modelNameKw = AFXStringKeyword(self.cmd, 'modelName', True,
                                            'Model-1')
        self.sourcePartNameKw = AFXStringKeyword(
            self.cmd, 'sourcePartName', True, 'Part-1')
        self.newPartNameKw = AFXStringKeyword(
            self.cmd, 'newPartName', True, 'LocallyRefinedPart')
        self.localModeKw = AFXIntKeyword(
            self.cmd, 'localMode', True, 0, evalExpression=False)
        self.leftInsetKw = AFXIntKeyword(self.cmd, 'leftInset', True, 1)
        self.rightInsetKw = AFXIntKeyword(self.cmd, 'rightInset', True, 1)
        self.bottomInsetKw = AFXIntKeyword(self.cmd, 'bottomInset', True, 1)
        self.topInsetKw = AFXIntKeyword(self.cmd, 'topInset', True, 1)
        self.allElementsKw = AFXBoolKeyword(
            self.cmd, 'allElements', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.sweepAxisKw = AFXIntKeyword(
            self.cmd, 'sweepAxis', True, 0, evalExpression=False)
        self.minScaledJacobianKw = AFXFloatKeyword(
            self.cmd, 'minScaledJacobian', True, 0.20)
        self.maxAspectRatioKw = AFXFloatKeyword(
            self.cmd, 'maxAspectRatio', True, 8.0)
        self.elementFamilyKw = AFXIntKeyword(
            self.cmd, 'elementFamily', True, 0, evalExpression=False)
        # Pick keywords must be constructed in pick-step order.
        self.elementsKw = AFXObjectKeyword(self.cmd, 'elements', True)
        self.explicitKw = AFXBoolKeyword(
            self.cmd, 'explicit', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.overwriteKw = AFXBoolKeyword(
            self.cmd, 'overwrite', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.createInstanceKw = AFXBoolKeyword(
            self.cmd, 'createInstance', AFXBoolKeyword.TRUE_FALSE, True, True)
        self.dialogStep = None
        self.pickStep = None

    def getFirstStep(self):
        self.cmd.setKeywordValuesToDefaults()
        self.dialogStep = AFXDialogStep(
            self, LocalRefineDB(self),
            'Set local refinement options, then select source mesh elements')
        return self.dialogStep

    def getNextStep(self, previousStep):
        if previousStep == self.dialogStep:
            if self.pickStep is None:
                self.pickStep = AFXPickStep(
                    self, self.elementsKw,
                    'Select a rectangular QUAD4 patch, a TET4 region, or a '
                    'rectangular block of structured HEX8 elements; click Done',
                    AFXPickStep.ELEMENTS, AFXPickStep.MANY, 1,
                    AFXPickStep.ARRAY)
            return self.pickStep
        return None


class MatchingFaceProcedure(AFXProcedure):

    def __init__(self, owner):
        AFXProcedure.__init__(self, owner)
        self.cmd = AFXGuiCommand(self, 'createMatchingFaceMesh',
                                 'transitionMesh_kernel')
        self.modelNameKw = AFXStringKeyword(self.cmd, 'modelName', True,
                                            'Model-1')
        self.sourcePartNameKw = AFXStringKeyword(
            self.cmd, 'sourcePartName', True, 'Part-1')
        self.newPartNameKw = AFXStringKeyword(
            self.cmd, 'newPartName', True, 'MatchedTransitionFace')
        self.fineI0Kw = AFXIntKeyword(self.cmd, 'fineI0', True, 2)
        self.fineI1Kw = AFXIntKeyword(self.cmd, 'fineI1', True, 4)
        self.fineJ0Kw = AFXIntKeyword(self.cmd, 'fineJ0', True, 2)
        self.fineJ1Kw = AFXIntKeyword(self.cmd, 'fineJ1', True, 4)
        self.facesKw = AFXObjectKeyword(self.cmd, 'faces', True)
        self.explicitKw = AFXBoolKeyword(
            self.cmd, 'explicit', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.overwriteKw = AFXBoolKeyword(
            self.cmd, 'overwrite', AFXBoolKeyword.TRUE_FALSE, True, False)
        self.createInstanceKw = AFXBoolKeyword(
            self.cmd, 'createInstance', AFXBoolKeyword.TRUE_FALSE, True, True)
        self.dialogStep = None
        self.pickStep = None

    def getFirstStep(self):
        self.cmd.setKeywordValuesToDefaults()
        self.dialogStep = AFXDialogStep(
            self, MatchingFaceDB(self),
            'Enter the local refinement box, then pick one meshed face')
        return self.dialogStep

    def getNextStep(self, previousStep):
        if previousStep == self.dialogStep:
            if self.pickStep is None:
                self.pickStep = AFXPickStep(
                    self, self.facesKw,
                    'Pick one meshed four-sided planar face (Part context)',
                    AFXPickStep.FACES, AFXPickStep.ONE, 1,
                    AFXPickStep.ARRAY)
            return self.pickStep
        return None
