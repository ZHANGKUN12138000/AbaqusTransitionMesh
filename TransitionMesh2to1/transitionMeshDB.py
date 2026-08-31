# -*- coding: utf-8 -*-
"""FOX Toolkit dialog definitions for Abaqus/CAE 2022."""
from abaqusGui import *


def _add_side_items(combo):
    combo.appendItem('Left (X-)', 0)
    combo.appendItem('Right (X+)', 1)
    combo.appendItem('Bottom (Y-)', 2)
    combo.appendItem('Top (Y+)', 3)


def _add_face_items(combo):
    combo.appendItem('X minimum (X-)', 0)
    combo.appendItem('X maximum (X+)', 1)
    combo.appendItem('Y minimum (Y-)', 2)
    combo.appendItem('Y maximum (Y+)', 3)
    combo.appendItem('Z minimum (Z-)', 4)
    combo.appendItem('Z maximum (Z+)', 5)


def _add_common_output(parent, form, include_family,
                       topology_label=None, topology_keyword=None):
    output = FXGroupBox(parent, 'Output', FRAME_GROOVE | LAYOUT_FILL_X)
    if include_family:
        family = AFXComboBox(output, 24, 2, 'Element family:',
                             form.elementFamilyKw, 0)
        family.appendItem('Shell: S4R + S3', 0)
        family.appendItem('Plane stress: CPS4R + CPS3', 1)
    if topology_label is not None:
        FXCheckButton(output, topology_label, topology_keyword, 0)
    FXCheckButton(output, 'Abaqus/Explicit element library',
                  form.explicitKw, 0)
    FXCheckButton(output, 'Create assembly instance',
                  form.createInstanceKw, 0)
    FXCheckButton(output, 'Overwrite same-name output part',
                  form.overwriteKw, 0)


def _add_regularity_controls(parent, form, include_sweep=False):
    quality = FXGroupBox(parent, 'Regular mapped/swept quality gate',
                         FRAME_GROOVE | LAYOUT_FILL_X)
    if include_sweep:
        sweep = AFXComboBox(quality, 20, 4, 'Sweep axis:',
                            form.sweepAxisKw, 0)
        sweep.appendItem('Auto', 0)
        sweep.appendItem('X', 1)
        sweep.appendItem('Y', 2)
        sweep.appendItem('Z', 3)
    row = FXMatrix(quality, 2, MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
    AFXTextField(row, 10, 'Minimum scaled Jacobian:',
                 form.minScaledJacobianKw, 0)
    AFXTextField(row, 10, 'Maximum edge aspect ratio:',
                 form.maxAspectRatioKw, 0)


class TransitionPlateDB(AFXDataDialog):

    def __init__(self, form):
        AFXDataDialog.__init__(
            self, form, '2-D Regular Mapped 2:1 Transition',
            self.OK | self.CANCEL, DIALOG_ACTIONS_SEPARATOR)
        main = FXVerticalFrame(self, LAYOUT_FILL_X | LAYOUT_FILL_Y)
        FXLabel(
            main,
            'Regular option: paired six-QUAD4 mapped templates terminate '
            'grid lines in a one-cell band. Coarse/fine blocks stay mapped; '
            'no face-centre fan and no hanging nodes.',
            None, JUSTIFY_LEFT | LAYOUT_FILL_X)
        identity = FXGroupBox(main, 'Model and new part',
                              FRAME_GROOVE | LAYOUT_FILL_X)
        AFXTextField(identity, 18, 'Model:', form.modelNameKw, 0)
        AFXTextField(identity, 18, 'New part:', form.partNameKw, 0)
        geometry = FXGroupBox(main, 'Plate and coarse base grid',
                              FRAME_GROOVE | LAYOUT_FILL_X)
        matrix = FXMatrix(geometry, 2, MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        AFXTextField(matrix, 12, 'Width:', form.widthKw, 0)
        AFXTextField(matrix, 12, 'Height:', form.heightKw, 0)
        AFXTextField(matrix, 12, 'Coarse divisions X:', form.nxKw, 0)
        AFXTextField(matrix, 12, 'Coarse divisions Y:', form.nyKw, 0)
        direction = FXGroupBox(main, 'Transition sides',
                               FRAME_GROOVE | LAYOUT_FILL_X)
        count = AFXComboBox(direction, 20, 2, 'Direction count:',
                            form.transitionCountKw, 0)
        count.appendItem('Two sides', 2)
        count.appendItem('Three sides', 3)
        side_row = FXMatrix(direction, 3, MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        side1 = AFXComboBox(side_row, 14, 4, 'Side 1:', form.side1Kw, 0)
        side2 = AFXComboBox(side_row, 14, 4, 'Side 2:', form.side2Kw, 0)
        side3 = AFXComboBox(side_row, 14, 4, 'Side 3:', form.side3Kw, 0)
        _add_side_items(side1)
        _add_side_items(side2)
        _add_side_items(side3)
        offsets = FXGroupBox(
            main, 'Distance from selected edge to fine region (coarse cells)',
            FRAME_GROOVE | LAYOUT_FILL_X)
        offset_matrix = FXMatrix(offsets, 2,
                                 MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        AFXTextField(offset_matrix, 10, 'Left:', form.leftOffsetKw, 0)
        AFXTextField(offset_matrix, 10, 'Right:', form.rightOffsetKw, 0)
        AFXTextField(offset_matrix, 10, 'Bottom:', form.bottomOffsetKw, 0)
        AFXTextField(offset_matrix, 10, 'Top:', form.topOffsetKw, 0)
        _add_regularity_controls(main, form, False)
        _add_common_output(
            main, form, True,
            'Generate all QUAD4 (regular paired mapped template)',
            form.allQuadKw)


class TransitionSolidDB(AFXDataDialog):

    def __init__(self, form):
        AFXDataDialog.__init__(
            self, form, '3-D Regular Mapped/Swept 2:1 Transition Solid',
            self.OK | self.CANCEL, DIALOG_ACTIONS_SEPARATOR)
        main = FXVerticalFrame(self, LAYOUT_FILL_X | LAYOUT_FILL_Y)
        FXLabel(
            main,
            'All-HEX option: build a regular all-QUAD source face, then sweep '
            'it to HEX8. XYZ mode uses paired 2:1 layer heights on the sweep '
            'axis. It does not convert tetrahedra through centroids.',
            None, JUSTIFY_LEFT | LAYOUT_FILL_X)
        identity = FXGroupBox(main, 'Model and new part',
                              FRAME_GROOVE | LAYOUT_FILL_X)
        AFXTextField(identity, 18, 'Model:', form.modelNameKw, 0)
        AFXTextField(identity, 18, 'New part:', form.partNameKw, 0)
        geometry = FXGroupBox(main, 'Solid and coarse base grid',
                              FRAME_GROOVE | LAYOUT_FILL_X)
        matrix = FXMatrix(geometry, 3, MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        AFXTextField(matrix, 11, 'Width X:', form.widthKw, 0)
        AFXTextField(matrix, 11, 'Height Y:', form.heightKw, 0)
        AFXTextField(matrix, 11, 'Depth Z:', form.depthKw, 0)
        AFXTextField(matrix, 11, 'Divisions X:', form.nxKw, 0)
        AFXTextField(matrix, 11, 'Divisions Y:', form.nyKw, 0)
        AFXTextField(matrix, 11, 'Divisions Z:', form.nzKw, 0)
        direction = FXGroupBox(main, 'Transition faces (choose 2 or 3)',
                               FRAME_GROOVE | LAYOUT_FILL_X)
        count = AFXComboBox(direction, 20, 2, 'Direction count:',
                            form.transitionCountKw, 0)
        count.appendItem('Two faces', 2)
        count.appendItem('Three faces', 3)
        face_row = FXMatrix(direction, 3, MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        face1 = AFXComboBox(face_row, 16, 6, 'Face 1:', form.face1Kw, 0)
        face2 = AFXComboBox(face_row, 16, 6, 'Face 2:', form.face2Kw, 0)
        face3 = AFXComboBox(face_row, 16, 6, 'Face 3:', form.face3Kw, 0)
        _add_face_items(face1)
        _add_face_items(face2)
        _add_face_items(face3)
        offsets = FXGroupBox(
            main, 'Distance from selected face to fine volume (coarse cells)',
            FRAME_GROOVE | LAYOUT_FILL_X)
        offset_matrix = FXMatrix(offsets, 3,
                                 MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        AFXTextField(offset_matrix, 9, 'X min:', form.xMinOffsetKw, 0)
        AFXTextField(offset_matrix, 9, 'X max:', form.xMaxOffsetKw, 0)
        AFXTextField(offset_matrix, 9, 'Y min:', form.yMinOffsetKw, 0)
        AFXTextField(offset_matrix, 9, 'Y max:', form.yMaxOffsetKw, 0)
        AFXTextField(offset_matrix, 9, 'Z min:', form.zMinOffsetKw, 0)
        AFXTextField(offset_matrix, 9, 'Z max:', form.zMaxOffsetKw, 0)
        _add_regularity_controls(main, form, True)
        _add_common_output(
            main, form, False,
            'Generate all HEX8 / C3D8R (regular mapped sweep)',
            form.allHexKw)


class LocalRefineDB(AFXDataDialog):

    def __init__(self, procedure):
        AFXDataDialog.__init__(
            self, procedure, 'Refine a Viewport-Selected Local Mesh Region',
            self.CONTINUE | self.CANCEL, DIALOG_ACTIONS_SEPARATOR)
        main = FXVerticalFrame(self, LAYOUT_FILL_X | LAYOUT_FILL_Y)
        FXLabel(
            main,
            'The source is copied to a new orphan-mesh part. The selected '
            'region is replaced there, and interface nodes are shared with '
            'the surrounding mesh. Regular all-QUAD mode replaces only the '
            'picked mapped block and preserves every boundary node.',
            None, JUSTIFY_LEFT | LAYOUT_FILL_X)
        identity = FXGroupBox(main, 'Source and safe output copy',
                              FRAME_GROOVE | LAYOUT_FILL_X)
        AFXTextField(identity, 18, 'Model:', procedure.modelNameKw, 0)
        AFXTextField(identity, 18, 'Meshed source part:',
                     procedure.sourcePartNameKw, 0)
        AFXTextField(identity, 18, 'New refined part:',
                     procedure.newPartNameKw, 0)
        mode_box = FXGroupBox(main, 'Local mode',
                              FRAME_GROOVE | LAYOUT_FILL_X)
        mode = AFXComboBox(mode_box, 34, 2, 'Selected mesh type:',
                           procedure.localModeKw, 0)
        mode.appendItem('2-D rectangular QUAD4 patch', 0)
        mode.appendItem('3-D TET4 / structured HEX8 region', 1)
        FXLabel(
            mode_box,
            '2-D: select a connected planar four-sided block. 3-D: select '
            'TET4 for robust mixed mode, or a rectangular structured HEX8 '
            'box when regular all-HEX output is enabled.',
            None, JUSTIFY_LEFT | LAYOUT_FILL_X)
        insets = FXGroupBox(
            main, '2-D transition ring (used by the QUAD4 patch mode)',
            FRAME_GROOVE | LAYOUT_FILL_X)
        FXLabel(
            insets,
            'Each inset is the number of original coarse element layers '
            'kept between the selected boundary and the refined center.',
            None, JUSTIFY_LEFT | LAYOUT_FILL_X)
        matrix = FXMatrix(insets, 2, MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        AFXTextField(matrix, 9, 'Left inset:', procedure.leftInsetKw, 0)
        AFXTextField(matrix, 9, 'Right inset:', procedure.rightInsetKw, 0)
        AFXTextField(matrix, 9, 'Bottom inset:', procedure.bottomInsetKw, 0)
        AFXTextField(matrix, 9, 'Top inset:', procedure.topInsetKw, 0)
        _add_regularity_controls(main, procedure, True)
        _add_common_output(
            main, procedure, True,
            'All QUAD4 / all HEX8 output (regular strategy when mappable)',
            procedure.allElementsKw)


class MatchingFaceDB(AFXDataDialog):

    def __init__(self, procedure):
        AFXDataDialog.__init__(
            self, procedure, 'Legacy: Match a Four-Sided Meshed Face',
            self.CONTINUE | self.CANCEL, DIALOG_ACTIONS_SEPARATOR)
        main = FXVerticalFrame(self, LAYOUT_FILL_X | LAYOUT_FILL_Y)
        FXLabel(
            main,
            'Creates a separate shell mesh whose four boundary node chains '
            'copy an already-meshed planar geometric face.',
            None, JUSTIFY_LEFT | LAYOUT_FILL_X)
        identity = FXGroupBox(main, 'Source and output',
                              FRAME_GROOVE | LAYOUT_FILL_X)
        AFXTextField(identity, 18, 'Model:', procedure.modelNameKw, 0)
        AFXTextField(identity, 18, 'Source part:',
                     procedure.sourcePartNameKw, 0)
        AFXTextField(identity, 18, 'New mesh part:',
                     procedure.newPartNameKw, 0)
        region = FXGroupBox(main, 'Fine base-cell box [I0,I1) x [J0,J1)',
                            FRAME_GROOVE | LAYOUT_FILL_X)
        matrix = FXMatrix(region, 2, MATRIX_BY_COLUMNS | LAYOUT_FILL_X)
        AFXTextField(matrix, 10, 'I0:', procedure.fineI0Kw, 0)
        AFXTextField(matrix, 10, 'I1:', procedure.fineI1Kw, 0)
        AFXTextField(matrix, 10, 'J0:', procedure.fineJ0Kw, 0)
        AFXTextField(matrix, 10, 'J1:', procedure.fineJ1Kw, 0)
        _add_common_output(main, procedure, False)
