from PySide6.QtGui import QIcon
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QGridLayout, QGroupBox, QHBoxLayout, QLabel,
    QLineEdit, QPushButton, QSplitter, QVBoxLayout, QWidget,
)

from BFEE2.commonTools import commonSlots
from BFEE2.ui import _ICON_PATH


class geometricAdvancedSettings(QWidget):
    """advanced settings for the geometrical route
    set pulling direction, non-standard solvent
    and number of stratification windows
    """

    def __init__(self):
        super().__init__()
        self._initUI()
        self._initSingalsSlots()
        self.setWindowTitle("Advanced settings for the geometrical route")
        self.setWindowIcon(QIcon(_ICON_PATH))
        self.setGeometry(0, 0, 0, 0)
        # self.show()

    def _initUI(self):
        """initialize UI for the geometrical advanced settings"""

        self.mainLayout = QVBoxLayout()

        # user-defined pulling direction
        self.userDefinedDirection = QGroupBox("User-defined separation direction")
        self.userDefinedDirectionLayout = QHBoxLayout()

        self.userDefinedDirectionLabel = QLabel("Reference:")
        self.userDefinedDirectionLineEdit = QLineEdit()
        self.userDefinedDirectionLayout.addWidget(self.userDefinedDirectionLabel)
        self.userDefinedDirectionLayout.addWidget(self.userDefinedDirectionLineEdit)

        self.userDefinedDirection.setLayout(self.userDefinedDirectionLayout)

        # non-standard solvent
        self.nonStandardSolvent = QGroupBox("User-provided large box")
        self.nonStandardSolventLayout = QGridLayout()

        self.nonStandardSolventPsfLabel = QLabel("psf/parm file:")
        self.nonStandardSolventPsfLineEdit = QLineEdit()
        self.nonStandardSolventPsfButton = QPushButton("Browse")
        self.nonStandardSolventPdbLabel = QLabel("pdb/rst7 file:")
        self.nonStandardSolventPdbLineEdit = QLineEdit()
        self.nonStandardSolventPdbButton = QPushButton("Browse")
        self.nonStandardSolventLayout.addWidget(self.nonStandardSolventPsfLabel, 0, 0)
        self.nonStandardSolventLayout.addWidget(
            self.nonStandardSolventPsfLineEdit, 0, 1
        )
        self.nonStandardSolventLayout.addWidget(self.nonStandardSolventPsfButton, 0, 2)
        self.nonStandardSolventLayout.addWidget(self.nonStandardSolventPdbLabel, 1, 0)
        self.nonStandardSolventLayout.addWidget(
            self.nonStandardSolventPdbLineEdit, 1, 1
        )
        self.nonStandardSolventLayout.addWidget(self.nonStandardSolventPdbButton, 1, 2)

        self.nonStandardSolvent.setLayout(self.nonStandardSolventLayout)

        # stratification
        self.stratification = QGroupBox("Stratification (number of strata)")
        self.stratificationLayout = QGridLayout()

        self.stratificationRMSDBoundLabel = QLabel("RMSD(Bound):")
        self.stratificationRMSDBoundLineEdit = QLineEdit("3")
        self.stratificationTheta = QLabel("Theta:")
        self.stratificationThetaLineEdit = QLineEdit("1")
        self.stratificationPhiLabel = QLabel("Phi:")
        self.stratificationPhiLineEdit = QLineEdit("1")
        self.stratificationPsiLabel = QLabel("Psi:")
        self.stratificationPsiLineEdit = QLineEdit("1")
        self.stratificationthetaLabel = QLabel("theta:")
        self.stratificationthetaLineEdit = QLineEdit("1")
        self.stratificationphiLabel = QLabel("phi:")
        self.stratificationphiLineEdit = QLineEdit("1")
        self.stratificationRLabel = QLabel("r:")
        self.stratificationRLineEdit = QLineEdit("5")
        self.stratificationRMSDUnboundLabel = QLabel("RMSD(Unbound):")
        self.stratificationRMSDUnboundLineEdit = QLineEdit("3")

        self.stratificationLayout.addWidget(self.stratificationRMSDBoundLabel, 0, 0)
        self.stratificationLayout.addWidget(self.stratificationRMSDBoundLineEdit, 0, 1)
        self.stratificationLayout.addWidget(self.stratificationTheta, 0, 2)
        self.stratificationLayout.addWidget(self.stratificationThetaLineEdit, 0, 3)
        self.stratificationLayout.addWidget(self.stratificationPhiLabel, 0, 4)
        self.stratificationLayout.addWidget(self.stratificationPhiLineEdit, 0, 5)
        self.stratificationLayout.addWidget(self.stratificationPsiLabel, 0, 6)
        self.stratificationLayout.addWidget(self.stratificationPsiLineEdit, 0, 7)
        self.stratificationLayout.addWidget(self.stratificationthetaLabel, 1, 0)
        self.stratificationLayout.addWidget(self.stratificationthetaLineEdit, 1, 1)
        self.stratificationLayout.addWidget(self.stratificationphiLabel, 1, 2)
        self.stratificationLayout.addWidget(self.stratificationphiLineEdit, 1, 3)
        self.stratificationLayout.addWidget(self.stratificationRLabel, 1, 4)
        self.stratificationLayout.addWidget(self.stratificationRLineEdit, 1, 5)
        self.stratificationLayout.addWidget(self.stratificationRMSDUnboundLabel, 1, 6)
        self.stratificationLayout.addWidget(
            self.stratificationRMSDUnboundLineEdit, 1, 7
        )

        self.stratification.setLayout(self.stratificationLayout)

        # compatibility
        self.compatibility = QGroupBox("Compatibility")
        self.compatibilityLayout = QGridLayout()

        self.pinDownProCheckbox = QCheckBox("Pinning down the protein")
        self.pinDownProCheckbox.setChecked(True)

        self.useOldCvCheckbox = QCheckBox("Use quaternion-based CVs")
        self.useOldCvCheckbox.setChecked(False)

        self.reflectingBoundaryCheckbox = QCheckBox("Use reflecting boundary")
        self.reflectingBoundaryCheckbox.setChecked(True)

        self.useCUDASOAIntegrator = QCheckBox("Use CUDASOA integrator")
        self.useCUDASOAIntegrator.setChecked(True)

        self.compatibilityLayout.addWidget(self.pinDownProCheckbox, 0, 0)
        self.compatibilityLayout.addWidget(self.useOldCvCheckbox, 0, 1)
        self.compatibilityLayout.addWidget(self.reflectingBoundaryCheckbox, 1, 0)
        self.compatibilityLayout.addWidget(self.useCUDASOAIntegrator, 1, 1)
        self.compatibility.setLayout(self.compatibilityLayout)

        # force field settings
        self.FFSettings = QGroupBox("Force field settings")
        self.FFSettingsLayout = QHBoxLayout()

        self.OPLSMixingRuleCheckbox = QCheckBox("OPLS mixing rules")
        self.OPLSMixingRuleCheckbox.setChecked(False)

        self.timestepLayout = QHBoxLayout()
        self.timestepLabel = QLabel("    Timestep:")
        self.timestepLineEdit = QLineEdit("2.0")
        self.timestepLayout.addWidget(self.timestepLabel)
        self.timestepLayout.addWidget(self.timestepLineEdit)

        self.FFSettingsLayout.addWidget(self.OPLSMixingRuleCheckbox)
        self.FFSettingsLayout.addLayout(self.timestepLayout)
        self.FFSettings.setLayout(self.FFSettingsLayout)

        # strategy settings
        self.strategy = QGroupBox("Strategy settings")
        self.strategyLayout = QHBoxLayout()

        self.considerRMSDCVCheckbox = QCheckBox(
            "Take into account RMSD CV (flexible ligand)"
        )
        self.considerRMSDCVCheckbox.setChecked(True)

        self.useGaWTMCheckbox = QCheckBox("Use GaWTM-eABF")
        self.useGaWTMCheckbox.setChecked(False)

        self.strategyLayout.addWidget(self.considerRMSDCVCheckbox)
        self.strategyLayout.addWidget(self.useGaWTMCheckbox)
        self.strategy.setLayout(self.strategyLayout)

        # membrane protein
        self.modeling = QGroupBox("Modeling")
        self.modelingLayout = QVBoxLayout()

        self.memProCheckbox = QCheckBox("Membrane protein")
        self.memProCheckbox.setChecked(False)

        self.neutralizeLigOnlyLayout = QHBoxLayout()
        self.neutralizeLigOnlyLabel = QLabel("Auto-neutralize ligand-only system by:")
        self.neutralizeLigOnlyCombobox = QComboBox()
        self.neutralizeLigOnlyCombobox.addItem("NaCl")
        self.neutralizeLigOnlyCombobox.addItem("KCl")
        self.neutralizeLigOnlyCombobox.addItem("CaCl2")
        self.neutralizeLigOnlyCombobox.addItem("None")
        self.neutralizeLigOnlyLayout.addWidget(self.neutralizeLigOnlyLabel)
        self.neutralizeLigOnlyLayout.addWidget(self.neutralizeLigOnlyCombobox)

        self.membraneSelectionLineEdit = QLineEdit()
        self.membraneSelectionLineEdit.setPlaceholderText("Amber membrane selection, e.g. resname POPC POPE")
        self.membraneSelectionLineEdit.setToolTip(
            "Amber step 8: cpptraj removes whole protein and membrane residues. "
            "Enter an MDAnalysis selection for the membrane only."
        )
        self.membraneSelectionLineEdit.hide()
        self.modelingLayout.addWidget(self.memProCheckbox)
        self.modelingLayout.addWidget(self.membraneSelectionLineEdit)
        self.modelingLayout.addLayout(self.neutralizeLigOnlyLayout)
        self.modeling.setLayout(self.modelingLayout)

        # parallel runs for error estimation
        self.parallelRuns = QGroupBox("Parallel runs")
        self.parallelRunsLayout = QHBoxLayout()

        self.parallelRunsLabel = QLabel("Number of parallel runs: ")
        self.parallelRunsLineEdit = QLineEdit("1")

        self.parallelRunsLayout.addWidget(self.parallelRunsLabel)
        self.parallelRunsLayout.addWidget(self.parallelRunsLineEdit)
        self.parallelRuns.setLayout(self.parallelRunsLayout)

        self.geometricAdvancedSettingsButtonLayout = QHBoxLayout()
        self.geometricAdvancedSettingsOKButton = QPushButton("OK")
        # self.geometricAdvancedSettingsCancelButton = QPushButton('Cancel')
        self.geometricAdvancedSettingsButtonLayout.addWidget(QSplitter())
        self.geometricAdvancedSettingsButtonLayout.addWidget(
            self.geometricAdvancedSettingsOKButton
        )
        # self.geometricAdvancedSettingsButtonLayout.addWidget(self.geometricAdvancedSettingsCancelButton)

        self.mainLayout.addWidget(self.userDefinedDirection)
        self.mainLayout.addWidget(self.nonStandardSolvent)
        self.mainLayout.addWidget(self.stratification)
        self.mainLayout.addWidget(self.compatibility)
        self.mainLayout.addWidget(self.FFSettings)
        self.mainLayout.addWidget(self.strategy)
        self.mainLayout.addWidget(self.modeling)
        self.mainLayout.addWidget(self.parallelRuns)
        self.mainLayout.addLayout(self.geometricAdvancedSettingsButtonLayout)
        self.setLayout(self.mainLayout)

    # below are slow functions
    def _toggleGaWTMBox(self, checked):
        """when enable GaWTM, restraint simulations and considering RMSD are not needed, and
        re-equilbration and double-wide simulations are necessary.
        """

        if checked:
            self.useCUDASOAIntegrator.setEnabled(False)
            self.useCUDASOAIntegrator.setChecked(False)
        else:
            self.useCUDASOAIntegrator.setEnabled(True)
            self.useCUDASOAIntegrator.setChecked(True)

    def _updateMembraneSelection(self):
        self.membraneSelectionLineEdit.setEnabled(
            self.memProCheckbox.isChecked() and self.considerRMSDCVCheckbox.isChecked()
        )

    def _toggleRMSDLineEdits(self, checked):
        """Enable or disable RMSD(Bound) and RMSD(Unbound) LineEdits based on checkbox state."""
        self.stratificationRMSDBoundLineEdit.setEnabled(checked)
        self.stratificationRMSDUnboundLineEdit.setEnabled(checked)

    def _initSingalsSlots(self):
        """initialize (connect) signial and slots for geometrical advanced settings"""

        self.nonStandardSolventPsfButton.clicked.connect(
            commonSlots.openFileDialog(
                "psf/parm/top", self.nonStandardSolventPsfLineEdit
            )
        )
        self.nonStandardSolventPdbButton.clicked.connect(
            commonSlots.openFileDialog("pdb/gro", self.nonStandardSolventPdbLineEdit)
        )
        self.geometricAdvancedSettingsOKButton.clicked.connect(self.close)
        self.membraneSelectionLineEdit.setEnabled(False)
        self.memProCheckbox.toggled.connect(self._updateMembraneSelection)
        self.considerRMSDCVCheckbox.toggled.connect(self._updateMembraneSelection)
        self.useGaWTMCheckbox.toggled.connect(self._toggleGaWTMBox)
        self.considerRMSDCVCheckbox.toggled.connect(self._toggleRMSDLineEdits)
