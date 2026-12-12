import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from BFEE2.postTreatment import postTreatment
from BFEE2.third_party.py_bar import FEPAnalyzer, NAMDParser


class PostTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / 'input'
        self.post = postTreatment(300, 'namd')

    def test_ti_right_endpoints(self):
        for order in ([0, .25, 1], [1, .25, 0]):
            for count in (1, 3):
                self.path.write_text(''.join(
                    f'lambda= {x} dA/dLambda={x + 1}\n' * count for x in order))
                x, y = self.post._tiLogFile(self.path)
                np.testing.assert_allclose(x, [0, .25, 1])
                np.testing.assert_allclose(y, np.array([0, .3125, 1.8125]) * count)

    def test_incomplete_ti(self):
        for order in ([], [0], [1, 1], [0, 0, 1], [0, 1, 1], [0, 1, .5]):
            self.path.write_text(''.join(f'lambda={x} dA/dlambda= 2\n' for x in order))
            with self.assertRaises(ValueError):
                self.post._tiLogFile(self.path)

    def test_partial_ti_is_not_a_binding_contribution(self):
        pmf = self.path.with_name('pmf')
        pmf.write_text('0 0\n1 2\n')
        for order in ([0, .5], [1, .5]):
            self.path.write_text(''.join(f'lambda={x} dA/dlambda=2\n' for x in order))
            self.assertAlmostEqual(self.post._tiLogFile(self.path)[1, -1], 1)
            with self.assertRaisesRegex(ValueError, 'complete TI'):
                self.post.alchemicalBindingFreeEnergy(
                    [pmf, '', self.path, '', pmf, '', '', ''], [1] * 9, jobType='pmf')

    def test_history(self):
        for n, half, error in ((1, None, 99999), (2, 1, 1), (4, 3, 1)):
            self.path.write_text(''.join(f'# frame\n0 0\n1 {i+1}\n' for i in range(n)))
            mid, last = self.post._readHistPMF(self.path)
            self.assertEqual(None if mid is None else mid[1, -1], half)
            self.assertEqual(last[1, -1], n)
            self.assertEqual(self.post.alchemicalFreeEnergyPMF(self.path), (n, error))

    def test_ligand_paths(self):
        for method in (self.post.geometricBindingFreeEnergy, self.post.geometricBindingFreeEnergyHistPMF):
            for index in (0, 7):
                files = ['missing'] * 8
                files[index] = ''
                with self.assertRaises(ValueError):
                    method(files, [1] * 8)
        self.path.write_text('0 1\n1 2\nlambda=0 dA/dlambda=2\nlambda=1 dA/dlambda=2\n')
        files = [self.path, '', self.path, '', self.path, '', '', '']
        calc = self.post.alchemicalBindingFreeEnergy
        with self.assertRaises(ValueError):
            calc(files, [1] * 9, jobType='pmf', rigidLigand=False)
        files[6:] = ['stale', 'stale']
        result, _ = calc(files, [1] * 9, jobType='pmf', rigidLigand=True)
        self.assertEqual(result[3], 0)

    def test_bidirectional(self):
        def window(a, b, v):
            return (f'#NEW FEP WINDOW: LAMBDA SET TO {a} LAMBDA2 {b}\n#STARTING COLLECTION\n'
                    + (f'FepEnergy: 0 0 0 0 0 {v}\n' if v else ''))
        a, b = window(0, .5, 1), window(.5, 1, 2)
        x, y = window(.5, 0, 3), window(1, .5, 4)
        reverse = self.path.with_name('reverse')
        self.path.write_text(a + b)
        reverse.write_text(y + x)
        _, pairs = NAMDParser(self.path, reverse).get_data()
        self.assertEqual([s[1][0] for s in pairs], [3, 4])
        gap = (a + window(.6, 1, 2), window(1, .6, 4) + x)
        for f, r in (gap, (a, x+y), (a+b, x), (a+a, x+y), (a+a, x+x), (a, x+x),
                     (a, window(.5, 0, None)), ('', ''), (a, y)):
            self.path.write_text(f)
            reverse.write_text(r)
            with self.assertRaises(RuntimeError):
                NAMDParser(self.path, reverse)

    def test_binding_window_direction_and_coverage(self):
        def sample(start, end, value):
            return (f'#NEW FEP WINDOW: LAMBDA SET TO {start} LAMBDA2 {end}\n#STARTING COLLECTION\n'
                    + f'FepEnergy: 0 0 0 0 0 {value}\n' * 100 + '#END\n')

        def write(name, text):
            path = self.path.with_name(name)
            path.write_text(text)
            return str(path)

        log = write('ti', 'lambda=0 dA/dlambda=2\nlambda=1 dA/dlambda=2\n')
        def binding(pair, method):
            return self.post.alchemicalBindingFreeEnergy(
                [*pair, log, log, *pair, '', ''], [1] * 9, jobType=method)[0]

        forward, backward = sample(0, 1, 2), sample(1, 0, -2)
        pair = (write('forward', forward), write('reverse', backward))
        for method in ('fep', 'bar'):
            expected = binding(pair, method)
            np.testing.assert_allclose(expected[[0, 2]], [2, -2])
            for text in (forward + backward, backward + forward, backward + sample(0.0, 1, 2)):
                with self.subTest(method=method, last=text.split('#NEW')[-1][:36]):
                    wide = write('wide', text)
                    np.testing.assert_allclose(binding((wide, ''), method), expected)
                    self.assertAlmostEqual(self.post._LDDMFreeStateFreeEnergy(wide, jobtype=method)[0], -2)
        for start, end in [(0, .5), (.5, 1)]:
            part = (write('forward', sample(start, end, 2)), write('reverse', sample(end, start, -2)))
            self.assertAlmostEqual(self.post.alchemicalFreeEnergy(*part)[0], 2)
            with self.assertRaisesRegex(ValueError, 'complete'):
                binding(part, 'fep')

    def test_merge(self):
        bounds = [(0, .25), (.25, 1)]
        samples = [(np.arange(6), np.arange(6)) for _ in bounds]
        analyzer = FEPAnalyzer(bounds, samples, 300)
        pair = (np.ones(3), np.ones(3))
        self.assertFalse(analyzer.MergeData([(1, .75), (.25, 1)], [pair, pair]))
        self.assertFalse(analyzer.MergeData(bounds, [pair, (np.ones(5), np.ones(3))]))
        np.testing.assert_array_equal(analyzer._deltaU_data[0][0], np.arange(6))
        self.assertTrue(analyzer.MergeData([(1, .7500001), (.75, 0)], [pair, pair]))
        np.testing.assert_array_equal(analyzer._deltaU_data[0], [[2, 4, 6], [1, 3, 5]])
        self.assertTrue(analyzer.MergeData(bounds, [pair, pair]))


class PostGuiTests(unittest.TestCase):
    def test_units(self):
        from BFEE2.gui import mainUI
        calls = []
        ui = SimpleNamespace(postPMFTypeBox=SimpleNamespace(currentText=lambda: 'Gromacs'),
                             _showGeometricResults=calls.append, _showAlchemicalResults=calls.append,
                             _showLDDMResults=calls.append)
        for i in range(3):
            ui.postTreatmentMainTabs = SimpleNamespace(currentIndex=lambda: i)
            mainUI._showFinalResults(ui)()
        self.assertEqual(calls, ['gromacs', 'namd', 'namd'])

    def test_double_wide(self):
        from BFEE2.gui import mainUI
        check = mainUI._alchemicalPostFiles
        p = __file__
        files = [p, 'stale', p, p, p, 'stale', p, p]
        self.assertEqual(check(files, False, False), [p, '', p, p, p, '', p, p])
        files[3], files[6], files[7] = '', '', 'stale'
        self.assertEqual(check(files, True, False), [p, '', p, '', p, '', '', ''])
        with self.assertRaisesRegex(ValueError, 'Step 4'):
            check(files, False, False)
        with self.assertRaisesRegex(ValueError, 'Step 1'):
            check(files, True, True)
        files[1] = files[5] = p
        self.assertEqual(check(files, True, True), [p, p, p, '', p, p, '', ''])
