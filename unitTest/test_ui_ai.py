import os
import threading
from types import SimpleNamespace
import unittest

from BFEE2.skills import AISkillExecutor


class SkillTests(unittest.TestCase):
    def test_native_tab(self):
        native = object()
        parent = SimpleNamespace(GromacsTab=native,
                                 preTreatmentMainTabs=SimpleNamespace(currentWidget=lambda: native))
        executor = AISkillExecutor(SimpleNamespace(parent=parent))
        for name, action in executor._get_skill_dispatch().items():
            if name != 'set_common_fields':
                with self.subTest(name=name), self.assertRaisesRegex(ValueError, 'Gromacs'):
                    action({'use_gawtm': True} if name == 'apply_overrides' else {})


class QtTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from BFEE2 import gui
        cls.gui = gui
        cls.app = gui.QApplication.instance() or gui.QApplication([])

    def test_unaligned_pmf_windows_not_saved_or_plotted(self):
        from unittest.mock import Mock, patch
        import numpy as np
        parent = Mock()
        parent.mergePmfBox.count.return_value = 2
        parent.mergePmfBox.item.side_effect = lambda i: SimpleNamespace(text=lambda: f'{i}.pmf')
        parent._getMergedPMF = lambda: self.gui.mainUI._getMergedPMF(parent)
        parent._getMergedHistPMF = lambda: self.gui.mainUI._getMergedHistPMF(parent)
        parent._mergeHistoryFiles = lambda: self.gui.mainUI._mergeHistoryFiles(parent)
        windows = [np.array([[0.325, 0.0], [0.375, 1.0], [0.425, 2.0]]),
                   np.array([[0.400, 0.0], [0.450, 1.0], [0.500, 2.0]])]
        with patch.object(self.gui.QMessageBox, 'warning') as warning, \
                patch.object(self.gui.QFileDialog, 'getSaveFileName') as save, \
                patch.object(self.gui.ploter, 'readPMF', side_effect=windows * 2), \
                patch.object(self.gui.ploter, 'readCompleteHistory', side_effect=[[w] for w in windows]), \
                patch.object(self.gui.ploter, 'plotPMF') as plot:
            parent.mergePmfHistoryRadio.isChecked.return_value = False
            self.gui.mainUI._savePMFs(parent)()
            self.gui.mainUI._plotPMFs(parent)()
            parent.mergePmfHistoryRadio.isChecked.return_value = True
            self.gui.mainUI._savePMFs(parent)()
            self.assertEqual(warning.call_count, 3)
            save.assert_not_called()
            plot.assert_not_called()

    def test_amber_membrane_rejected_before_output_dialog(self):
        from unittest.mock import Mock, patch
        parent = Mock()
        parent.preTreatmentMainTabs.currentIndex.return_value = 0
        parent.forceFieldCombobox.currentText.return_value = 'Amber'
        generate = self.gui.mainUI._generateInputFiles(parent)
        for route in ('Geometrical', 'Alchemical'):
            parent.selectStrategyCombobox.currentText.return_value = route
            parent.geometricAdvancedSettings.memProCheckbox.isChecked.return_value = route == 'Geometrical'
            parent.alchemicalAdvancedSettings.memProCheckbox.isChecked.return_value = route == 'Alchemical'
            with patch.object(self.gui.QMessageBox, 'warning') as warning, \
                    patch.object(self.gui.QFileDialog, 'getExistingDirectory', return_value='') as choose:
                generate()
                warning.assert_called_once()
                self.assertIn('membrane', warning.call_args[0][2])
                choose.assert_not_called()
                parent.forceFieldCombobox.currentText.return_value = 'CHARMM'
                generate()
                choose.assert_called_once()
                parent.forceFieldCombobox.currentText.return_value = 'Amber'

    def test_amber_membrane_controls(self):
        geo = self.gui.geometricAdvancedSettings()
        parent = SimpleNamespace(geometricAdvancedSettings=geo, forceFieldCombobox=self.gui.QComboBox(),
                                 forceFieldAddButton=self.gui.QPushButton(), forceFieldClearButton=self.gui.QPushButton(),
                                 forceFieldFilesBox=self.gui.QWidget())
        parent.forceFieldCombobox.addItems(['CHARMM', 'Amber'])
        parent.forceFieldCombobox.setCurrentText('Amber')
        self.gui.mainUI._changeFFButtonState(parent)
        self.assertFalse(geo.membraneSelectionLineEdit.isHidden())
        self.assertFalse(geo.membraneSelectionLineEdit.isEnabled())
        self.assertFalse(geo.neutralizeLigOnlyCombobox.isEnabled())
        geo.memProCheckbox.setChecked(True)
        self.assertTrue(geo.membraneSelectionLineEdit.isEnabled())
        geo.considerRMSDCVCheckbox.setChecked(False)
        self.assertFalse(geo.membraneSelectionLineEdit.isEnabled())
        parent.forceFieldCombobox.setCurrentText('CHARMM')
        self.gui.mainUI._changeFFButtonState(parent)
        self.assertTrue(geo.membraneSelectionLineEdit.isHidden())
        self.assertTrue(geo.neutralizeLigOnlyCombobox.isEnabled())

    def test_override_force_field_and_membrane(self):
        geo = self.gui.geometricAdvancedSettings()
        alc = self.gui.alchemicalAdvancedSettings()
        parent = SimpleNamespace(geometricAdvancedSettings=geo, alchemicalAdvancedSettings=alc,
                                 forceFieldCombobox=self.gui.QComboBox(), GromacsTab=object(),
                                 forceFieldAddButton=self.gui.QPushButton(), forceFieldClearButton=self.gui.QPushButton(),
                                 forceFieldFilesBox=self.gui.QWidget(),
                                 preTreatmentMainTabs=SimpleNamespace(currentWidget=lambda: None))
        parent.forceFieldCombobox.addItems(['CHARMM', 'Amber'])
        parent._changeFFButtonState = lambda: self.gui.mainUI._changeFFButtonState(parent)
        apply = AISkillExecutor(SimpleNamespace(parent=parent))._skill_apply_overrides
        apply({'select_membrane': 'resname LIP', 'membrane_protein': True, 'force_field': 'amber'})
        self.assertEqual(geo.membraneSelectionLineEdit.text(), 'resname LIP')
        self.assertFalse(geo.neutralizeLigOnlyCombobox.isEnabled())
        apply({'neutralize_ligand_only': 'KCl', 'force_field': 'charmm'})
        self.assertEqual(geo.neutralizeLigOnlyCombobox.currentText(), 'KCl')
        self.assertEqual(alc.neutralizeLigOnlyCombobox.currentText(), 'KCl')
        with self.assertRaises(ValueError):
            apply({'force_field': 'Amber', 'neutralize_ligand_only': 'NaCl'})
        self.assertEqual(parent.forceFieldCombobox.currentText(), 'CHARMM')

    def test_split_overrides(self):
        geo = self.gui.geometricAdvancedSettings()
        alc = self.gui.alchemicalAdvancedSettings()
        parent = SimpleNamespace(geometricAdvancedSettings=geo, alchemicalAdvancedSettings=alc,
                                 forceFieldCombobox=self.gui.QComboBox(), GromacsTab=object(),
                                 preTreatmentMainTabs=SimpleNamespace(currentWidget=lambda: None))
        apply = AISkillExecutor(SimpleNamespace(parent=parent))._skill_apply_overrides
        apply({'use_gawtm': True, 'use_lddm': True})
        for key, value in [('use_cudasoa', True), ('consider_rmsd_cv', True),
                           ('use_wtm_lambda_abf', True), ('double_wide', False),
                           ('re_equilibration', False)]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                apply({key: value})
        self.assertFalse(geo.useCUDASOAIntegrator.isChecked())
        self.assertFalse(alc.considerRMSDCVCheckbox.isChecked())
        apply({'use_cudasoa': False, 'use_gawtm': False, 'double_wide': False, 'use_lddm': False})
        self.assertFalse(geo.useCUDASOAIntegrator.isChecked())
        self.assertFalse(alc.doubleWideCheckbox.isChecked())
        geo.useOldCvCheckbox.setEnabled(False)
        with self.assertRaises(ValueError):
            apply({'use_lddm': True, 'use_quaternion_cv': True})
        self.assertFalse(alc.LDDMCheckbox.isChecked())

    def test_modal_dialog_defers_skills(self):
        from queue import SimpleQueue
        from unittest.mock import Mock
        dialog = self.gui.AIAssistantDialog()
        dialog._replies = SimpleQueue()
        dialog._replies.put((True, 'new settings'))
        dialog.skillExecutor.execute = Mock()
        warning = self.gui.QMessageBox()
        warning.setModal(True)
        warning.show()
        try:
            self.assertIs(self.app.activeModalWidget(), warning)
            dialog._receiveReply()
            dialog.skillExecutor.execute.assert_not_called()
        finally:
            warning.close()
        dialog._receiveReply()
        dialog.skillExecutor.execute.assert_called_once_with('new settings')

    def test_async_reply(self):
        calls = []
        def post(url, **kwargs):
            calls.append((threading.current_thread(), url, kwargs))
            return SimpleNamespace(status_code=503)

        parent = self.gui.QWidget()
        parent.mainSettings = SimpleNamespace(currentTheme='light')
        for key in ('APIAddress', 'Key', 'Model', 'Temperature', 'TopP'):
            value = 'https://example.invalid' if key == 'APIAddress' else '1'
            setattr(parent.mainSettings, f'openAICompatible{key}LineEdit', self.gui.QLineEdit(value))
        parent.mainSettings.openAICompatibleReasoningEffortComboBox = self.gui.QComboBox()
        dialog = self.gui.AIAssistantDialog(parent, post=post)
        dialog.inputLineEdit.setText('first')
        dialog._sendMessage()
        old = dialog._replies
        dialog.inputLineEdit.setText('second')
        dialog._sendMessage()
        self.assertIs(old, dialog._replies)
        self.assertFalse(dialog.sendButton.isEnabled())
        dialog._clearMessageHistory()
        self.assertEqual(old.get(timeout=2), (False, 'API request failed: 503'))
        old.put((True, 'stale'))
        dialog._receiveReply()
        self.assertEqual(dialog.messageHistory, '')
        self.assertEqual(len(calls), 1)
        self.assertIsNot(calls[0][0], threading.current_thread())
        self.assertEqual(calls[0][2]['timeout'], 30)
        self.assertTrue(dialog.sendButton.isEnabled())
