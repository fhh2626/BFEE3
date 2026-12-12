from PySide6.QtGui import QIcon
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QGridLayout, QGroupBox, QHBoxLayout, QLabel,
    QLineEdit, QPushButton, QSplitter, QVBoxLayout, QWidget,
)

from BFEE2.ui import _ICON_PATH


class alchemicalAdvancedSettings(QWidget):
    """advanced settings for the alchemical route
    set the number of stratification windows
    """

    def __init__(self):
        super().__init__()
        self._initUI()
        self._initSingalsSlots()
        self.setWindowTitle("Advanced settings for the alchemical route")
        self.setWindowIcon(QIcon(_ICON_PATH))
        self.setGeometry(0, 0, 0, 0)
        # self.show()

    def _initUI(self):
        """initialize UI for the alchemical advanced settings"""

        self.mainLayout = QVBoxLayout()

        # stratification windows
        self.stratification = QGroupBox("Stratification (number of strata)")
        self.stratificationLayout = QGridLayout()

        self.boundLigandLabel = QLabel("Ligand/Bound state:")
        self.boundLigandLineEdit = QLineEdit("200")
        self.unboundLigandLabel = QLabel("Ligand/Unbound state:")
        self.unboundLigandLineEdit = QLineEdit("100")
        self.boundRestraintsLabel = QLabel("Restraints/Bound state:")
        self.boundRestraintsLineEdit = QLineEdit("200")
        self.unboundRestraintsLabel = QLabel("Restraints/Unbound state:")
        self.unboundRestraintsLineEdit = QLineEdit("100")

        self.stratificationLayout.addWidget(self.boundLigandLabel, 0, 0)
        self.stratificationLayout.addWidget(self.boundLigandLineEdit, 0, 1)
        self.stratificationLayout.addWidget(self.unboundLigandLabel, 0, 2)
        self.stratificationLayout.addWidget(self.unboundLigandLineEdit, 0, 3)
        self.stratificationLayout.addWidget(self.boundRestraintsLabel, 1, 0)
        self.stratificationLayout.addWidget(self.boundRestraintsLineEdit, 1, 1)
        self.stratificationLayout.addWidget(self.unboundRestraintsLabel, 1, 2)
        self.stratificationLayout.addWidget(self.unboundRestraintsLineEdit, 1, 3)

        self.stratification.setLayout(self.stratificationLayout)

        # double-wide simulation
        self.doubleWide = QGroupBox("Double-wide sampling simulation")
        self.doubleWideLayout = QGridLayout()

        self.doubleWideCheckbox = QCheckBox(
            "Generate input files for double-wide sampling"
        )
        self.doubleWideCheckbox.setChecked(True)
        self.doubleWideLayout.addWidget(self.doubleWideCheckbox)
        self.doubleWide.setLayout(self.doubleWideLayout)

        # minimize before sampling in each window
        self.minBeforeSample = QGroupBox("Minimization before sampling")
        self.minBeforeSampleLayout = QVBoxLayout()

        self.minBeforeSampleCheckbox = QCheckBox(
            "Minimize before sampling in each window"
        )
        self.minBeforeSampleCheckbox.setChecked(False)
        self.minBeforeSampleLayout.addWidget(self.minBeforeSampleCheckbox)
        self.minBeforeSample.setLayout(self.minBeforeSampleLayout)

        # compatibility
        self.compatibility = QGroupBox("Compatibility")
        self.compatibilityLayout = QGridLayout()

        self.pinDownProCheckbox = QCheckBox("Pinning down the protein")
        self.pinDownProCheckbox.setChecked(True)

        self.useOldCvCheckbox = QCheckBox("Use quaternion-based CVs")
        self.useOldCvCheckbox.setChecked(False)

        self.useCUDASOAIntegrator = QCheckBox("Use CUDASOA integrator")
        self.useCUDASOAIntegrator.setChecked(True)

        self.compatibilityLayout.addWidget(self.pinDownProCheckbox, 0, 0)
        self.compatibilityLayout.addWidget(self.useOldCvCheckbox, 0, 1)
        self.compatibilityLayout.addWidget(self.useCUDASOAIntegrator, 1, 0)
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
        self.strategyLayout = QGridLayout()

        self.considerRMSDCVCheckbox = QCheckBox(
            "Take into account RMSD CV (flexible ligand)"
        )
        self.considerRMSDCVCheckbox.setChecked(True)

        self.reEqCheckbox = QCheckBox("Re-equilibration after histogram")
        self.reEqCheckbox.setChecked(True)

        self.LDDMCheckbox = QCheckBox("Use LDDM strategy")
        self.LDDMCheckbox.setChecked(False)

        self.useWTMLambdaABFCheckbox = QCheckBox("Use WTM-lambdaABF")
        self.useWTMLambdaABFCheckbox.setChecked(False)

        self.strategyLayout.addWidget(self.considerRMSDCVCheckbox, 0, 0)
        self.strategyLayout.addWidget(self.reEqCheckbox, 0, 1)
        self.strategyLayout.addWidget(self.LDDMCheckbox, 1, 0)
        self.strategyLayout.addWidget(self.useWTMLambdaABFCheckbox, 1, 1)
        self.strategy.setLayout(self.strategyLayout)

        # membrane protein
        self.modeling = QGroupBox("Modeling (avaiable for CHARMM FF)")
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

        self.modelingLayout.addWidget(self.memProCheckbox)
        self.modelingLayout.addLayout(self.neutralizeLigOnlyLayout)
        self.modeling.setLayout(self.modelingLayout)

        self.alchemicalAdvancedSettingsButtonLayout = QHBoxLayout()
        self.alchemicalAdvancedSettingsOKButton = QPushButton("OK")
        # self.alchemicalAdvancedSettingsCancelButton = QPushButton('Cancel')
        self.alchemicalAdvancedSettingsButtonLayout.addWidget(QSplitter())
        self.alchemicalAdvancedSettingsButtonLayout.addWidget(
            self.alchemicalAdvancedSettingsOKButton
        )
        # self.alchemicalAdvancedSettingsButtonLayout.addWidget(self.alchemicalAdvancedSettingsCancelButton)

        self.mainLayout.addWidget(self.stratification)
        self.mainLayout.addWidget(self.doubleWide)
        self.mainLayout.addWidget(self.compatibility)
        self.mainLayout.addWidget(self.FFSettings)
        self.mainLayout.addWidget(self.strategy)
        self.mainLayout.addWidget(self.minBeforeSample)
        self.mainLayout.addWidget(self.modeling)
        self.mainLayout.addLayout(self.alchemicalAdvancedSettingsButtonLayout)
        self.setLayout(self.mainLayout)

    # below are slow functions
    def _toggleLDDMBox(self, checked):
        """when enable LDDM, restraint simulations and considering RMSD are not needed, and
        re-equilbration and double-wide simulations are necessary.
        """

        if checked:
            self.boundRestraintsLineEdit.setEnabled(False)
            self.unboundRestraintsLineEdit.setEnabled(False)
            self.considerRMSDCVCheckbox.setChecked(False)
            self.considerRMSDCVCheckbox.setEnabled(False)
            self.reEqCheckbox.setChecked(True)
            self.reEqCheckbox.setEnabled(False)
            self.doubleWideCheckbox.setChecked(True)
            self.doubleWideCheckbox.setEnabled(False)
            self.minBeforeSampleCheckbox.setChecked(False)
            self.minBeforeSampleCheckbox.setEnabled(False)
            self.useWTMLambdaABFCheckbox.setChecked(False)
            self.useWTMLambdaABFCheckbox.setEnabled(False)
        else:
            self.boundRestraintsLineEdit.setEnabled(True)
            self.unboundRestraintsLineEdit.setEnabled(self.considerRMSDCVCheckbox.isChecked())
            self.considerRMSDCVCheckbox.setEnabled(True)
            self.reEqCheckbox.setEnabled(True)
            self.doubleWideCheckbox.setEnabled(True)
            self.minBeforeSampleCheckbox.setEnabled(True)
            self.useWTMLambdaABFCheckbox.setEnabled(True)

    def _toggleRMSDLineEdit(self, checked):
        """Enable or disable Restraints/Unbound State LineEdit based on RMSD CV checkbox state."""
        self.unboundRestraintsLineEdit.setEnabled(checked)

    def _initSingalsSlots(self):
        """initialize (connect) signals and slots for the alchemical advanced settings"""

        self.LDDMCheckbox.toggled.connect(self._toggleLDDMBox)
        self.considerRMSDCVCheckbox.toggled.connect(self._toggleRMSDLineEdit)
        self.alchemicalAdvancedSettingsOKButton.clicked.connect(self.close)
