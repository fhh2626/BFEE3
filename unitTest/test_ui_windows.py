"""Exercise the real main window without reading user settings or making requests."""
import os
import tempfile
import unittest
from unittest.mock import patch


class WindowTests(unittest.TestCase):
    def test_geometric_pmf_defaults_follow_engine(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from BFEE2 import gui

        app = gui.QApplication.instance() or gui.QApplication([])
        self.addCleanup(app.setStyleSheet, app.styleSheet())
        with tempfile.TemporaryDirectory() as tmp, \
                patch('BFEE2.ui.mainSettings.user_config_dir', return_value=tmp), \
                patch.object(gui.mainUI, '_showMDEngineVersionWarning'):
            window = gui.mainUI()
            self.addCleanup(window.deleteLater)
            self.addCleanup(window.close)
            fields = (window.fcRMSDLineEdit, window.fcThetaLineEdit, window.fcPhiLineEdit,
                      window.fcPsiLineEdit, window.fcthetaLineEdit, window.fcphiLineEdit,
                      window.postRstarLineEdit)
            namd = ['10'] + ['0.1'] * 5 + ['30']
            gromacs = ['4184'] + ['0.4184'] * 5 + ['3']
            self.assertEqual(window.postPMFTypeBox.currentText(), 'NAMD')
            self.assertEqual([field.text() for field in fields], namd)
            window.postTemperatureLineEdit.setText('310')
            window.rLineEdit.setText('distance.pmf')
            for engine, expected in [('Gromacs', gromacs), ('NAMD', namd)]:
                for field in fields:
                    field.setText('12')
                window.postPMFTypeBox.setCurrentText(engine)
                self.assertEqual([field.text() for field in fields], expected)
                self.assertEqual(window.postTemperatureLineEdit.text(), '310')
                self.assertEqual(window.rLineEdit.text(), 'distance.pmf')
            window.geometricRigidLigandRadioButton.setChecked(True)
            window.postPMFTypeBox.setCurrentText('Gromacs')
            self.assertFalse(window.fcRMSDLineEdit.isEnabled())
            window.geometricFlexibleLigandRadioButton.setChecked(True)
            self.assertEqual(window.fcRMSDLineEdit.text(), '4184')

    def test_presets_keep_route_settings_independent(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from BFEE2 import gui

        app = gui.QApplication.instance() or gui.QApplication([])
        self.addCleanup(app.setStyleSheet, app.styleSheet())
        with tempfile.TemporaryDirectory() as tmp, \
                patch('BFEE2.ui.mainSettings.user_config_dir', return_value=tmp), \
                patch.object(gui.mainUI, '_showMDEngineVersionWarning'), \
                patch.object(gui.QMessageBox, 'information'), \
                patch.object(gui.mainUI, '_showLigandTypeDialog') as choose:
            window = gui.mainUI()
            self.addCleanup(window.deleteLater)
            self.addCleanup(window.close)
            geo = window.geometricAdvancedSettings.considerRMSDCVCheckbox
            alc = window.alchemicalAdvancedSettings
            ai = window.aiAssistantDialog.skillExecutor
            for kind in ('flexible', 'rigid'):
                enabled = kind == 'flexible'
                choose.return_value = kind
                for preset, target, other in (
                    (window.quickGeometricProteinLigandAction.trigger, geo, alc.considerRMSDCVCheckbox),
                    (window.quickAlchemicalProteinLigandAction.trigger, alc.considerRMSDCVCheckbox, geo),
                    (lambda: ai._skill_protein_ligand_geometric({'ligand_type': kind}), geo, alc.considerRMSDCVCheckbox),
                    (lambda: ai._skill_protein_ligand_alchemical({'ligand_type': kind}), alc.considerRMSDCVCheckbox, geo),
                ):
                    target.setChecked(not enabled)
                    other.setChecked(not enabled)
                    preset()
                    self.assertEqual(target.isChecked(), enabled)
                    self.assertEqual(other.isChecked(), not enabled)

            alc.considerRMSDCVCheckbox.setChecked(True)
            ai._skill_protein_protein_geometric({})
            self.assertTrue(alc.considerRMSDCVCheckbox.isChecked())
            geo.setChecked(True)
            ai._skill_protein_ligand_lddm({})
            self.assertTrue(geo.isChecked())
            choose.return_value = 'flexible'
            window.quickGeometricProteinLigandAction.trigger()
            window.selectStrategyCombobox.setCurrentText('Alchemical')
            self.assertTrue(alc.LDDMCheckbox.isChecked())
            self.assertFalse(alc.considerRMSDCVCheckbox.isChecked())
            self.assertFalse(alc.unboundRestraintsLineEdit.isEnabled())

    def test_simulation_presets_follow_input_tab(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from BFEE2 import gui

        app = gui.QApplication.instance() or gui.QApplication([])
        self.addCleanup(app.setStyleSheet, app.styleSheet())
        with tempfile.TemporaryDirectory() as tmp, \
                patch('BFEE2.ui.mainSettings.user_config_dir', return_value=tmp), \
                patch.object(gui.mainUI, '_showMDEngineVersionWarning'), \
                patch.object(gui.QMessageBox, 'information') as info, \
                patch.object(gui.mainUI, '_showLigandTypeDialog', return_value='flexible') as choose:
            window = gui.mainUI()
            self.addCleanup(window.deleteLater)
            self.addCleanup(window.close)
            presets = (window.quickGeometricProteinProteinAction, window.quickGeometricProteinLigandAction,
                       window.quickAlchemicalProteinLigandAction, window.quickLDDMProteinLigandAction)
            window.preTreatmentMainTabs.setCurrentWidget(window.GromacsTab)
            for action in presets:
                self.assertFalse(action.isEnabled(), action.text())
                action.trigger()
            choose.assert_not_called()
            info.assert_not_called()
            self.assertEqual(window.selectMDEngineCombobox.currentText(), 'Gromacs')
            self.assertEqual(window.selectStrategyCombobox.currentText(), 'Geometrical')
            self.assertTrue(window.quickAISettingAction.isEnabled())

            window.preTreatmentMainTabs.setCurrentWidget(window.NAMDTab)
            for action in presets:
                self.assertTrue(action.isEnabled(), action.text())
            window.quickLDDMProteinLigandAction.trigger()
            self.assertTrue(window.alchemicalAdvancedSettings.LDDMCheckbox.isChecked())
            self.assertEqual(window.selectStrategyCombobox.currentText(), 'Alchemical')

    def test_large_box_paths_only_checked_for_geometric_namd_inputs(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from BFEE2 import gui

        app = gui.QApplication.instance() or gui.QApplication([])
        self.addCleanup(app.setStyleSheet, app.styleSheet())
        with tempfile.TemporaryDirectory() as tmp, \
                patch('BFEE2.ui.mainSettings.user_config_dir', return_value=tmp), \
                patch.object(gui.mainUI, '_showMDEngineVersionWarning'), \
                patch.object(gui.QFileDialog, 'getExistingDirectory', return_value=tmp), \
                patch.object(gui.QMessageBox, 'information'), \
                patch.object(gui.QMessageBox, 'warning') as warning, \
                patch.object(gui.inputGenerator, 'inputGenerator') as generator:
            window = gui.mainUI()
            self.addCleanup(window.deleteLater)
            self.addCleanup(window.close)
            generate = window._generateInputFiles()
            backend = generator.return_value
            window.forceFieldCombobox.setCurrentText('Amber')
            window.mainSettings.vmdLineEdit.clear()
            for field in (window.psfLineEdit, window.coorLineEdit, window.topLineEdit,
                          window.gromacsPdbLineEdit, window.gromacsLigandOnlyPdbLineEdit,
                          window.gromacsLigandOnlyTopLineEdit):
                field.setText(__file__)
            geo = window.geometricAdvancedSettings
            geo.nonStandardSolventPsfLineEdit.setText(__file__)
            geo.nonStandardSolventPdbLineEdit.setText(os.path.join(tmp, 'missing.pdb'))
            window.selectStrategyCombobox.setCurrentText('Geometrical')
            generate()
            backend.generateNAMDGeometricFiles.assert_not_called()
            self.assertIn('missing.pdb', warning.call_args[0][2])

            window.selectStrategyCombobox.setCurrentText('Alchemical')
            window.mainSettings.vmdLineEdit.setText(os.path.join(tmp, 'missing-vmd'))
            window.forceFieldFilesBox.addItem(os.path.join(tmp, 'missing.prm'))
            generate()
            backend.generateNAMDAlchemicalFiles.assert_called_once()
            self.assertEqual(backend.generateNAMDAlchemicalFiles.call_args.kwargs['forceFieldFiles'], [])
            window.selectStrategyCombobox.setCurrentText('Geometrical')
            window.forceFieldCombobox.setCurrentText('CHARMM')
            window.mainSettings.vmdLineEdit.clear()
            window.forceFieldFilesBox.clear()
            window.forceFieldFilesBox.addItem(__file__)
            geo.nonStandardSolventPdbLineEdit.clear()
            generate()
            self.assertIn('both large box files', warning.call_args[0][2])
            backend.generateNAMDGeometricFiles.assert_not_called()
            geo.nonStandardSolventPdbLineEdit.setText(__file__)
            window.mainSettings.vmdLineEdit.setText(os.path.join(tmp, 'missing-vmd'))
            geo.considerRMSDCVCheckbox.setChecked(False)
            generate()
            backend.generateNAMDGeometricFiles.assert_called_once()
            geo.considerRMSDCVCheckbox.setChecked(True)
            generate()
            self.assertIn('missing-vmd', warning.call_args[0][2])
            backend.generateNAMDGeometricFiles.assert_called_once()
            window.preTreatmentMainTabs.setCurrentWidget(window.GromacsTab)
            window.mainSettings.vmdLineEdit.setText(os.path.join(tmp, 'missing-vmd'))
            generate()
            backend.generateGromacsGeometricFiles.assert_called_once()

    def test_history_merge_rejects_incomplete_window(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from pathlib import Path
        from BFEE2 import gui

        app = gui.QApplication.instance() or gui.QApplication([])
        self.addCleanup(app.setStyleSheet, app.styleSheet())
        with tempfile.TemporaryDirectory() as tmp, \
                patch('BFEE2.ui.mainSettings.user_config_dir', return_value=tmp), \
                patch.object(gui.mainUI, '_showMDEngineVersionWarning'), \
                patch.object(gui.QMessageBox, 'warning') as warn:
            window = gui.mainUI()
            self.addCleanup(window.deleteLater)
            self.addCleanup(window.close)
            path = Path(tmp) / 'test.hist.czar.pmf'
            window.mergePmfBox.addItem(str(path))
            partial = '# 0 1 3 0\n0 0\n1 1\n'
            path.write_text(partial)
            self.assertIsNone(window._getMergedHistPMF())
            self.assertIn('No complete', warn.call_args[0][2])
            path.write_text(partial + '2 2\n\n' + partial)
            frames = window._getMergedHistPMF()
            self.assertIn('Skipped 1', warn.call_args[0][2])
            self.assertEqual([len(frame) for frame in frames], [3])

    def test_about_scrolls_with_fixed_ok_button(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from BFEE2 import gui

        app = gui.QApplication.instance() or gui.QApplication([])
        self.addCleanup(app.setStyleSheet, app.styleSheet())
        with tempfile.TemporaryDirectory() as tmp, \
                patch('BFEE2.ui.mainSettings.user_config_dir', return_value=tmp), \
                patch.object(gui.mainUI, '_showMDEngineVersionWarning'):
            window = gui.mainUI()
            self.addCleanup(window.deleteLater)
            self.addCleanup(window.close)
            observed = {}

            def inspect_about():
                dialog = app.activeModalWidget()
                try:
                    browser = dialog.findChild(gui.QTextBrowser)
                    ok = dialog.findChild(gui.QDialogButtonBox).button(gui.QDialogButtonBox.Ok)
                    observed['height'] = dialog.maximumHeight()
                    observed['text'] = browser.toPlainText()
                    observed['html'] = browser.toHtml()
                    observed['external'] = browser.openExternalLinks()
                    dialog.resize(dialog.width(), 320)
                    bar = browser.verticalScrollBar()
                    before = ok.mapTo(dialog, ok.rect().center())
                    bar.setValue(bar.maximum())
                    observed['scroll'] = bar.value()
                    observed['fixed'] = ok.isVisible() and before == ok.mapTo(dialog, ok.rect().center())
                    ok.click()
                    observed['accepted'] = dialog.result() == gui.QDialog.Accepted
                finally:
                    if dialog and dialog.isVisible():
                        dialog.reject()

            gui.QtCore.QTimer.singleShot(0, inspect_about)
            window.aboutAction.trigger()
            self.assertLessEqual(observed['height'], window.screen().availableGeometry().height() * 0.8)
            self.assertGreater(observed['scroll'], 0)
            self.assertTrue(observed['fixed'] and observed['accepted'])
            self.assertTrue(observed['external'])
            self.assertIn('Please cite Zhou et al.', observed['text'])
            self.assertIn('Please also consider citing Fu et al.', observed['text'])
            self.assertIn('Restraints: Fu et al.', observed['text'])
            self.assertIn('Hermans et al.', observed['text'])
            self.assertIn('https://pubs.acs.org/jcisd8/article/66/22/14259/', observed['html'])
            self.assertIn('https://www.nature.com/articles/s41596-021-00676-1#citeas', observed['html'])
            self.assertEqual(observed['html'].count('href="mailto:'), 2)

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
