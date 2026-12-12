import io
from pathlib import Path
import tempfile
import unittest

from unitTest.commonTools import checkAllFiles, compareTwoFiles


class FileTests(unittest.TestCase):
    def test_compare_eof(self):
        with tempfile.TemporaryDirectory() as tmp:
            ref = Path(tmp, 'a')
            target = Path(tmp, 'BFEE', 'a')
            target.parent.mkdir()
            ref.write_text(' a \n')
            with self.assertRaises(AssertionError):
                checkAllFiles(tmp, tmp, ['a'])
            target.write_text('a')
            self.assertTrue(compareTwoFiles(ref, target))
            target.write_text('a\n\n')
            self.assertFalse(compareTwoFiles(ref, target))
            self.assertFalse(compareTwoFiles(target, ref))
            with self.assertRaises(AssertionError):
                checkAllFiles(tmp, tmp, ['a'])

    def test_final_frame(self):
        from BFEE2.commonTools.ploter import readFrame
        stream = io.StringIO('# comment\n0 2\n\n0 0')
        self.assertEqual(readFrame(stream), 2)
        last = readFrame(stream)
        self.assertIsNot(last, False)
        self.assertEqual(last, 0.0)
        self.assertIs(readFrame(stream), False)

    def test_window_merge_grid_alignment(self):
        import numpy as np
        from BFEE2.commonTools.ploter import mergePMF, mergeHistPMF
        a = np.array([[0.325, 0.0], [0.375, 1.0], [0.425, 2.0]])
        b = np.array([[0.400, 0.0], [0.450, 1.0], [0.500, 2.0]])
        # Legacy callers retain the original fallback. The GUI requires all windows.
        np.testing.assert_array_equal(mergePMF([a.copy(), b.copy()]), a)
        with self.assertRaisesRegex(ValueError, 'alignment'):
            mergePMF([a.copy(), b.copy()], requireAll=True)
        with self.assertRaisesRegex(ValueError, 'alignment'):
            mergeHistPMF([[a.copy()], [b.copy()]], requireAll=True)
        with self.assertRaisesRegex(ValueError, 'grids'):
            mergePMF([a.copy(), np.array([[0.375, 0.0], [0.475, 1.0]])], requireAll=True)
        with self.assertRaisesRegex(ValueError, 'empty'):
            mergeHistPMF([[a.copy()], []], requireAll=True)
        with self.assertRaisesRegex(ValueError, 'spacing'):
            mergeHistPMF([[a.copy()], [np.array([[0.425, 1.0], [0.525, 2.0]])]], requireAll=True)
        aligned = np.array([[0.375, 0.0], [0.425, 1.0], [0.475, 2.0]])
        expected = np.vstack([a, [0.475, 3.0]])
        np.testing.assert_allclose(mergePMF([aligned.copy(), a.copy()], requireAll=True), expected)
        np.testing.assert_allclose(mergeHistPMF([[a.copy()], [aligned.copy()]], requireAll=True)[0], expected)

    def test_pairing(self):
        from BFEE2.commonTools.ploter import pairGaWTMFiles, pairGaWTMHistFiles
        for pair, suffix in [(pairGaWTMFiles, ''), (pairGaWTMHistFiles, '.hist')]:
            x, y = [f'{d}/p.abf1{suffix}.czar.pmf' for d in 'xy']
            a, b, c = [f'{d}/p.reweightamd1.cumulant{suffix}.pmf' for d in 'xyz']
            with self.subTest(suffix=suffix):
                pairs = pair([y, x, a, b])[0]
                self.assertEqual([p[:2] for p in pairs], [(y, b), (x, a)])
                self.assertEqual(pair([x, b])[0][0][:2], (x, b))
                self.assertEqual(pair([y, x, a, c])[0][0][:2], (y, c))
                for paths in ([x, b, c], [x, y, c]):
                    with self.assertRaisesRegex(ValueError, 'Ambiguous'):
                        pair(paths)
                if suffix:
                    single = 'x/p.reweightamd1.cumulant.pmf'
                    self.assertEqual(pair([x, single, a])[0], [(x, a, True)])
                    self.assertEqual(pair([x, single])[0], [(x, single, False)])
