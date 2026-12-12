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
