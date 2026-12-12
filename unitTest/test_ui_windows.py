"""Exercise the real main window without reading user settings or making requests."""
import os
import tempfile
import unittest
from unittest.mock import patch


class WindowTests(unittest.TestCase):
    def test_dialogs_in_main_window(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from BFEE2 import gui
        from BFEE2.ui.aiAssistant import AIAssistantDialog
        from BFEE2.ui.alchemicalSettings import alchemicalAdvancedSettings
        from BFEE2.ui.geometricSettings import geometricAdvancedSettings
        from BFEE2.ui.mainSettings import mainSettings

        app = gui.QApplication.instance() or gui.QApplication([])
        self.addCleanup(app.setStyleSheet, app.styleSheet())
        with tempfile.TemporaryDirectory() as tmp, \
                patch('BFEE2.ui.mainSettings.user_config_dir', return_value=tmp), \
                patch.object(gui.mainUI, '_showMDEngineVersionWarning'):
            window = gui.mainUI()
            self.addCleanup(window.deleteLater)
            self.addCleanup(window.close)
            for attr, cls in [('mainSettings', mainSettings),
                              ('geometricAdvancedSettings', geometricAdvancedSettings),
                              ('alchemicalAdvancedSettings', alchemicalAdvancedSettings),
                              ('aiAssistantDialog', AIAssistantDialog)]:
                self.assertIs(getattr(gui, cls.__name__), cls)
                self.assertIs(type(getattr(window, attr)), cls)
            self.assertFalse(window.windowIcon().isNull())
            self.assertTrue(app.styleSheet())
            self.assertIs(window.aiAssistantDialog.parent, window)
            self.assertTrue(window.aiAssistantDialog.isHidden())

            geo = window.geometricAdvancedSettings
            self.assertFalse(geo.windowIcon().isNull())
            geo.considerRMSDCVCheckbox.setChecked(False)
            self.assertFalse(geo.stratificationRMSDBoundLineEdit.isEnabled())
            self.assertFalse(geo.stratificationRMSDUnboundLineEdit.isEnabled())
            alc = window.alchemicalAdvancedSettings
            alc.LDDMCheckbox.setChecked(True)
            self.assertFalse(alc.considerRMSDCVCheckbox.isEnabled())
            self.assertTrue(alc.doubleWideCheckbox.isChecked())
            self.assertFalse(alc.doubleWideCheckbox.isEnabled())

            settings = window.mainSettings
            window.modernLightAction.trigger()
            self.assertEqual(settings.currentTheme, 'light')
            settings.vmdLineEdit.setText('test-path')
            settings.settingsOKButton.click()
            restored = mainSettings()
            self.addCleanup(restored.deleteLater)
            self.assertEqual(restored.vmdLineEdit.text(), 'test-path')
            self.assertEqual(restored.currentTheme, 'light')
