import os

from appdirs import user_config_dir
from PySide6.QtGui import QIcon
from PySide6.QtWidgets import (
    QComboBox, QGridLayout, QGroupBox, QHBoxLayout, QLabel,
    QLineEdit, QPushButton, QSplitter, QVBoxLayout, QWidget,
)

from BFEE2.commonTools import commonSlots
from BFEE2.ui import _ICON_PATH

__DEFAULT_OPENROUTER_BASE_URL__ = "https://openrouter.ai/api/v1"


class mainSettings(QWidget):
    """settings in the menubar
    set pathes of third-party softwares (VMD, gmx and tleap)
    """

    def __init__(self):
        super().__init__()
        self.config_dir = user_config_dir("BFEE2", "chinfo")
        # test if config directory exists
        if not os.path.exists(self.config_dir):
            # create it if not exists
            os.makedirs(self.config_dir)
        self._initUI()
        self._initSingalsSlots()
        self.setWindowTitle("Settings")
        self.setWindowTitle("Settings")
        self.setWindowIcon(QIcon(_ICON_PATH))
        self.currentTheme = "dark"  # Default theme
        self._readConfig()
        # self.setGeometry(0,0,0,0)
        # self.show()

    def _initUI(self):
        """settings GUI"""

        self.mainLayout = QVBoxLayout()

        # third party softward
        self.thirdPartySoftware = QGroupBox("Third party software:")
        self.thirdPartySoftwareGridLayout = QGridLayout()

        # vmd
        self.vmdLabel = QLabel("VMD:")
        self.vmdLineEdit = QLineEdit()
        self.vmdButton = QPushButton("Browse")
        self.thirdPartySoftwareGridLayout.addWidget(self.vmdLabel, 0, 0)
        self.thirdPartySoftwareGridLayout.addWidget(self.vmdLineEdit, 0, 1)
        self.thirdPartySoftwareGridLayout.addWidget(self.vmdButton, 0, 2)

        # online AI assistant
        self.onlineAIService = QGroupBox("Online OpenAI-Compatible AI Service:")
        self.onlineAIServiceGridLayout = QGridLayout()

        # OpenAI-compatible API
        self.openAICompatibleAPIAddressLabel = QLabel(
            "API Address:"
        )
        self.openAICompatibleAPIAddressLineEdit = QLineEdit(
            __DEFAULT_OPENROUTER_BASE_URL__
        )
        self.openAICompatibleKeyLabel = QLabel("API Key:")
        self.openAICompatibleKeyLineEdit = QLineEdit("")
        self.openAICompatibleModelLabel = QLabel("Model:")
        self.openAICompatibleModelLineEdit = QLineEdit("")
        self.openAICompatibleReasoningEffortLabel = QLabel("Reasoning Effort:")
        self.openAICompatibleReasoningEffortComboBox = QComboBox()
        self.openAICompatibleReasoningEffortComboBox.addItems(
            ["low", "medium", "high"]
        )
        self.openAICompatibleReasoningEffortComboBox.setCurrentText("medium")
        self.openAICompatibleTemperatureLabel = QLabel("Temperature:")
        self.openAICompatibleTemperatureLineEdit = QLineEdit("")
        self.openAICompatibleTopPLabel = QLabel("Top P:")
        self.openAICompatibleTopPLineEdit = QLineEdit("")
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleAPIAddressLabel, 0, 0
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleAPIAddressLineEdit, 0, 1
        )
        self.onlineAIServiceGridLayout.addWidget(self.openAICompatibleKeyLabel, 1, 0)
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleKeyLineEdit, 1, 1
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleModelLabel, 2, 0
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleModelLineEdit, 2, 1
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleReasoningEffortLabel, 3, 0
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleReasoningEffortComboBox, 3, 1
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleTemperatureLabel, 4, 0
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleTemperatureLineEdit, 4, 1
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleTopPLabel, 5, 0
        )
        self.onlineAIServiceGridLayout.addWidget(
            self.openAICompatibleTopPLineEdit, 5, 1
        )

        # OK and Cancel
        self.settingsButtonLayout = QHBoxLayout()
        self.settingsOKButton = QPushButton("OK")
        self.settingsButtonLayout.addWidget(QSplitter())
        self.settingsButtonLayout.addWidget(self.settingsOKButton)

        self.thirdPartySoftware.setLayout(self.thirdPartySoftwareGridLayout)
        self.onlineAIService.setLayout(self.onlineAIServiceGridLayout)

        self.mainLayout.addWidget(self.thirdPartySoftware)
        self.mainLayout.addWidget(self.onlineAIService)
        self.mainLayout.addLayout(self.settingsButtonLayout)
        self.setLayout(self.mainLayout)

    def _initSingalsSlots(self):
        """initialize singals and slots"""
        self.vmdButton.clicked.connect(
            commonSlots.openFileDialog("exe", self.vmdLineEdit)
        )
        # self.gromacsButton.clicked.connect(commonSlots.openFileDialog('exe', self.gromacsLineEdit))
        # self.tleapButton.clicked.connect(commonSlots.openFileDialog('exe', self.tleapLineEdit))
        self.settingsOKButton.clicked.connect(self._OKSlot())

    def _readConfig(self):
        """read the config saving paths for third-party softwares"""
        if not os.path.exists(f"{self.config_dir}/3rdSoft.ini"):
            return

        with open(f"{self.config_dir}/3rdSoft.ini", "r") as cFile:
            lines = [line.strip() for line in cFile.readlines()]

        if not lines:
            return

        self.vmdLineEdit.setText(lines[0])

        if len(lines) >= 8:
            self.openAICompatibleAPIAddressLineEdit.setText(lines[1])
            self.openAICompatibleKeyLineEdit.setText(lines[2])
            self.openAICompatibleModelLineEdit.setText(lines[3])
            if lines[4] in ("low", "medium", "high"):
                self.openAICompatibleReasoningEffortComboBox.setCurrentText(lines[4])
            self.openAICompatibleTemperatureLineEdit.setText(lines[5])
            self.openAICompatibleTopPLineEdit.setText(lines[6])
            saved_theme = lines[7]
        elif len(lines) >= 7:
            # Previous OpenAI-compatible config without reasoning effort.
            self.openAICompatibleAPIAddressLineEdit.setText(lines[1])
            self.openAICompatibleKeyLineEdit.setText(lines[2])
            self.openAICompatibleModelLineEdit.setText(lines[3])
            self.openAICompatibleTemperatureLineEdit.setText(lines[4])
            self.openAICompatibleTopPLineEdit.setText(lines[5])
            saved_theme = lines[6]
        else:
            # Legacy OpenRouter-only config: VMD, key, model, temperature, top_p, theme.
            if len(lines) > 1:
                self.openAICompatibleAPIAddressLineEdit.setText(
                    __DEFAULT_OPENROUTER_BASE_URL__
                )
                self.openAICompatibleKeyLineEdit.setText(lines[1])
            if len(lines) > 2:
                self.openAICompatibleModelLineEdit.setText(lines[2])
            if len(lines) > 3:
                self.openAICompatibleTemperatureLineEdit.setText(lines[3])
            if len(lines) > 4:
                self.openAICompatibleTopPLineEdit.setText(lines[4])
            saved_theme = lines[5] if len(lines) > 5 else ""

        # Read theme
        if saved_theme:
            self.currentTheme = saved_theme

    def _writeConfig(self):
        """write the config saving paths for third-party softwares"""

        with open(f"{self.config_dir}/3rdSoft.ini", "w") as cFile:
            cFile.write(self.vmdLineEdit.text() + "\n")
            cFile.write(self.openAICompatibleAPIAddressLineEdit.text() + "\n")
            cFile.write(self.openAICompatibleKeyLineEdit.text() + "\n")
            cFile.write(self.openAICompatibleModelLineEdit.text() + "\n")
            cFile.write(
                self.openAICompatibleReasoningEffortComboBox.currentText() + "\n"
            )
            cFile.write(self.openAICompatibleTemperatureLineEdit.text() + "\n")
            cFile.write(self.openAICompatibleTopPLineEdit.text() + "\n")
            cFile.write(self.currentTheme + "\n")

    def _OKSlot(self):
        """the slot corresponding the OK button"""

        def f():
            self._writeConfig()
            self.close()

        return f
