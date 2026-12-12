import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from BFEE2.postTreatment import RStarError, RStarTooLargeError, postTreatment
from BFEE2.third_party.py_bar import FEPAnalyzer, NAMDParser


class PostTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / 'input'
        self.post = postTreatment(300, 'namd')

    def test_restraint_contribution_ignores_pmf_offset(self):
        calculate = self.post._geometricRestraintContribution
        pmf = np.array([[0., 1.], [1., 0.]])
        for rmsd in (False, True):
            expected = calculate(pmf, 0.1, rmsd=rmsd)
            for offset in (-500, 500):
                with self.subTest(rmsd=rmsd, offset=offset):
                    shifted = pmf.copy()
                    shifted[1] += offset
                    shifted.setflags(write=False)
                    self.assertAlmostEqual(calculate(shifted, 0.1, rmsd=rmsd), expected)

    def test_geometric_rstar_range(self):
        self.path.write_text('10 0\n11 1\n12 2\n')
        files = [''] + [self.path] * 6 + ['']
        for method in (self.post.geometricBindingFreeEnergy, self.post.geometricBindingFreeEnergyHistPMF):
            for r in (-1, 0, 9.99, 12.01, np.nan, np.inf, -np.inf):
                error = RStarTooLargeError if r > 12 else RStarError
                with self.subTest(method=method.__name__, r=r):
                    with self.assertRaisesRegex(error, r'r\* .*\[10\.0, 12\.0\]'):
                        method(files, [0, .1, .1, .1, .1, .1, r, 0])
            for r in (10, 10.5, 12):
                with self.subTest(method=method.__name__, r=r):
                    result = method(files, [0, .1, .1, .1, .1, .1, r, 0])
                    if isinstance(result, tuple):
                        result, errors = result
                        self.assertTrue(np.isnan(errors).all())  # Only one PMF frame.
                    self.assertTrue(np.isfinite(result).all())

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
        for n, half, error in ((1, None, np.nan), (2, 1, 1), (4, 3, 1)):
            self.path.write_text(''.join(f'# frame\n0 0\n1 {i+1}\n' for i in range(n)))
            mid, last = self.post._readHistPMF(self.path)
            self.assertEqual(None if mid is None else mid[1, -1], half)
            self.assertEqual(last[1, -1], n)
            np.testing.assert_equal(self.post.alchemicalFreeEnergyPMF(self.path), (n, error))

    def test_missing_ti_errors_propagate_to_total(self):
        pmf = self.path.with_name('pmf')
        pmf.write_text('# frame\n0 0\n1 1\n# frame\n0 0\n1 2\n')
        self.path.write_text('lambda=0 dA/dlambda=2\nlambda=1 dA/dlambda=2\n')
        files = [pmf, '', self.path, self.path, pmf, '', self.path, self.path]
        calculate = self.post.alchemicalBindingFreeEnergy
        expected, errors = calculate(files, [1] * 9, jobType='pmf')
        self.assertTrue(np.isfinite(errors).all())
        for missing in ((3,), (7,), (3, 7)):
            with self.subTest(missing=missing):
                paths = [p if i not in missing else '' for i, p in enumerate(files)]
                result, errors = calculate(paths, [1] * 9, jobType='pmf')
                np.testing.assert_array_equal(result, expected)
                np.testing.assert_array_equal(np.isnan(errors), [False, 3 in missing, False, 7 in missing, False, True])

    def test_history_frame_separators(self):
        from BFEE2.commonTools import ploter

        saved = self.path.with_name('saved.hist.pmf')
        expected = np.array([[[0, 0], [1, 10]], [[0, 2], [1, 15]]])
        for separator in ('# frame\n', '\n', '  \n\n  # 1\n# 0 1 2 0\n\n'):
            with self.subTest(separator=separator):
                self.path.write_text('0 0\n1 10\n' + separator + '0 2\n1 15')
                frames = ploter.readHistPMF(self.path)
                np.testing.assert_array_equal(frames, expected)
                np.testing.assert_allclose(ploter.parseHistFile(self.path), np.sqrt([50, 114.5]))
                self.assertEqual(self.post.alchemicalFreeEnergyPMF(self.path), (13, 3))
                merged = ploter.mergeHistPMF([frames], requireAll=True)
                ploter.writeHistPMF(saved, merged)
                np.testing.assert_array_equal(ploter.readHistPMF(saved), merged)
                self.assertEqual(self.post.alchemicalFreeEnergyPMF(saved), (13, 3))

    def test_mixed_history_separators_and_truncated_tail(self):
        from BFEE2.commonTools import ploter

        self.path.write_text('0 0\n1 7\n# frame\n0 0\n1 10\n\n0 0\n1 13\n\n0 0')
        self.assertEqual(len(ploter.readHistPMF(self.path)), 4)
        with self.assertWarnsRegex(UserWarning, 'Skipped 1 incomplete'):
            self.assertEqual(self.post.alchemicalFreeEnergyPMF(self.path), (13, 3))

    def test_history_consumers_skip_only_truncated_prefixes(self):
        from BFEE2.commonTools import ploter

        full = '0 0\n0.5 1\n1 2\n'
        prefix = '0 0\n0.5 1\n'
        self.path.write_text(prefix + '\n' + full)
        with self.assertWarnsRegex(UserWarning, 'Skipped 1'):
            self.assertEqual(self.post.alchemicalFreeEnergyPMF(self.path)[0], 2)
        with self.assertWarnsRegex(UserWarning, 'Skipped 1'):
            self.assertEqual(len(ploter.parseHistFile(self.path)), 1)
        with self.path.open() as stream:
            self.assertAlmostEqual(ploter.readFrame(stream), np.sqrt(0.5))
            self.assertGreater(stream.tell(), 0)
            self.assertAlmostEqual(ploter.readFrame(stream), np.sqrt(5 / 3))
            self.assertIs(ploter.readFrame(stream), False)
        for text in ('0 0\n1 2\n0.5 1\n', '0 0\n0.1 1\n1 2\n', '0 0\n0.5 broken\n1 2\n',
                     full + '# 0 0.5 3 0\n3 nan\n3 0', full + '# 0 0.5 3 0\n0 0\n0.4 2'):
            self.path.write_text(text)
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.post._readHistPMF(self.path)
        self.path.write_text('# 0 0.5 3 0\n' + prefix)
        with self.assertRaisesRegex(ValueError, 'No complete'):
            ploter.correctGaWTMHist(self.path, self.path)

    def test_history_partial_line_and_header_change(self):
        full = '0 0\n1 1\n2 2\n'
        for tail in ('0', '0 0\n1', '0 0\n1 2e-', '# 0 1 3 0\n'):
            self.path.write_text(full + '\n' + tail)
            with self.subTest(tail=tail), self.assertWarnsRegex(UserWarning, 'Skipped 1'):
                self.assertEqual(self.post.alchemicalFreeEnergyPMF(self.path)[0], 2)
        self.path.write_text('# 0 1 3 0\n' + full + '# 0 2 3 0\n0 0\n')
        with self.assertRaisesRegex(ValueError, 'Inconsistent'):
            self.post._readHistPMF(self.path)

    def test_partial_number_before_restart(self):
        from BFEE2.commonTools import ploter

        full = '0 0\n1 1\n2 2\n'
        self.path.write_text(full + '\n0 0\n1 2e-\n# frame\n' + full)
        with self.assertWarnsRegex(UserWarning, 'Skipped 1'):
            frames = ploter.readCompleteHistory(self.path, keep_slots=True)
        self.assertEqual(len(frames), 3)
        self.assertIsNone(frames[1])
        self.assertEqual([len(f) for f in ploter.readHistPMF(self.path)], [3, 1, 3])
        self.path.write_text('0 0\n1 2e-\n2 2\n')
        with self.assertRaisesRegex(ValueError, 'Invalid History PMF row'):
            self.post._readHistPMF(self.path)

    def test_history_correction_preserves_time_slots(self):
        from BFEE2.commonTools import ploter

        correction = self.path.with_name('correction')
        full = '0 0\n1 1\n2 2\n\n'
        partial = '0 0\n1 1\n\n'
        self.path.write_text(partial + full + full)
        correction.write_text(''.join(f'0 {x}\n1 {x}\n2 {x}\n\n' for x in (10, 20, 30)))
        with self.assertWarnsRegex(UserWarning, 'Skipped 1'):
            corrected = ploter.correctGaWTMHist(self.path, correction)
        self.assertEqual([f[0, 1] for f in corrected], [20, 30])
        correction.write_text(full + partial + full)
        with self.assertWarnsRegex(UserWarning, 'Skipped 1'):
            corrected = ploter.correctGaWTMHist(self.path, correction, keep_slots=True)
        self.assertEqual(corrected[:2], [None, None])
        merged = ploter.mergeHistPMF([corrected], requireAll=True)
        self.assertEqual(len(merged), 1)
        np.testing.assert_equal(merged[0][:, 1], [0, 2, 4])

    def test_truncated_tail_does_not_stretch_other_histories(self):
        from BFEE2.commonTools import ploter

        correction = self.path.with_name('correction')
        full = '0 0\n1 1\n\n' * 2
        values = '0 10\n1 11\n\n0 20\n1 21\n\n'
        for pmf_tail, correction_tail in [('0 0', ''), ('', '0 30')]:
            self.path.write_text(full + pmf_tail)
            correction.write_text(values + correction_tail)
            with self.assertWarnsRegex(UserWarning, 'Skipped 1'):
                corrected = ploter.correctGaWTMHist(self.path, correction)
            self.assertEqual([frame[0, 1] for frame in corrected], [10, 20])
        a = np.array([[0., 0.], [1., 1.]])
        b = np.array([[1., 0.], [2., 10.]])
        c = np.array([[1., 0.], [2., 20.]])
        merged = ploter.mergeHistPMF([[a.copy(), a.copy(), None], [b.copy(), c.copy()]], requireAll=True)
        self.assertEqual([frame[-1, 1] for frame in merged], [11, 21])
        complete = ploter.mergeHistPMF([[a.copy() for _ in range(3)], [b, c]], requireAll=True)
        self.assertEqual([frame[-1, 1] for frame in complete], [11, 16, 21])

    def test_interrupted_dimension_line_and_joined_restart(self):
        from BFEE2.commonTools.historyPMF import readCompleteHistory

        full = '# 1\n# 0 1 3 0\n0 0\n1 1\n2 2\n'
        for interrupted, resume in [('# 1', ''), ('# 1\n', full),
                                    ('# 1\n# 0 1 3 0\n0 0\n1 2e-', full),
                                    ('# 1\n# 0 1 3 0\n0 0\n1 1\n2 1.23', full)]:
            with self.subTest(interrupted=interrupted):
                self.path.write_text(full * 2 + interrupted + resume)
                messages = []
                frames = readCompleteHistory(self.path, keep_slots=True, on_warning=messages.append)
                self.assertEqual(len(messages), 1)
                self.assertIn('Skipped 1', messages[0])
                self.assertEqual(len(frames), 4 if resume else 3)
                self.assertIsNone(frames[2])
                if resume:
                    np.testing.assert_array_equal(frames[0], frames[-1])

    def test_header_only_restart_and_single_correction(self):
        from BFEE2.commonTools import ploter

        header = '# 1\n# 0 1 3 0\n\n'
        full = header + '0 0\n1 1\n2 2\n'
        self.path.write_text(full + header + full)
        with self.assertWarnsRegex(UserWarning, 'Skipped 1'):
            frames = ploter.readCompleteHistory(self.path, keep_slots=True)
        self.assertEqual(len(frames), 3)
        self.assertIsNone(frames[1])
        self.path.write_text(full)
        correction = self.path.with_name('correction')
        for data in ('0 1\n', '0 1\n1 2\n'):
            correction.write_text(header + data)
            with self.subTest(data=data), self.assertRaisesRegex(ValueError, 'No complete'):
                ploter.correctGaWTMHist(self.path, correction, False)
        correction.write_text(full)
        result = ploter.correctGaWTMHist(self.path, correction, False)
        np.testing.assert_equal(result[0][:, 1], [0, 2, 4])

    def test_truncated_history_uses_last_complete_frame(self):
        self.path.write_text('# frame\n0 0\n1 10\n# frame\n0 0\n')
        with self.assertWarnsRegex(UserWarning, 'Skipped 1 incomplete'):
            self.assertEqual(self.post.alchemicalFreeEnergyPMF(self.path)[0], 10)

        # The incomplete frame must not change the midpoint for error estimation.
        frames = ''.join(f'# frame\n0 0\n0.5 1\n1 {v}\n' for v in (7, 10))
        self.path.write_text(frames + '# frame\n0 0\n0.5 2\n')
        messages = []
        post = postTreatment(300, 'namd', on_warning=messages.append)
        self.assertEqual(post.alchemicalFreeEnergyPMF(self.path), (10, 3))
        self.assertEqual(len(messages), 1)
        self.assertIn(str(self.path), messages[0])

    def test_history_requires_complete_frame(self):
        for text in ('# frame\n0 0\n', '# 1\n# 0.0 0.5 3 0\n0 0\n0.5 1\n',
                     '# 1\n# 0.0 0.5 3 0\n\n0 0\n0.5 1\n'):
            self.path.write_text(text)
            with self.assertRaisesRegex(ValueError, 'No complete'):
                self.post._readHistPMF(self.path)

    def test_history_rejects_shifted_grid(self):
        self.path.write_text('# frame\n0 0\n1 10\n# frame\n0 0\n0.5 2\n')
        with self.assertRaisesRegex(ValueError, 'Inconsistent'):
            self.post._readHistPMF(self.path)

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

    def test_bar_bootstrap_requires_more_than_one_possible_block_per_direction(self):
        def analyze(forward, backward):
            samples = (np.ones(forward), -np.ones(backward))
            return FEPAnalyzer([(0, 1)], [samples], 300).BAR_free_energy(block_size=50)

        for forward, backward in [(49, 100), (100, 49), (50, 50), (50, 100), (100, 50)]:
            with self.subTest(forward=forward, backward=backward):
                with self.assertRaisesRegex(RuntimeError, 'more than 50 samples'):
                    analyze(forward, backward)
        from unittest.mock import patch
        with patch.object(FEPAnalyzer, '_BAR_estimator') as estimate:
            with self.assertRaisesRegex(RuntimeError, 'Insufficient samples'):
                analyze(10, 10)
            estimate.assert_not_called()
        _, energies, errors = analyze(51, 51)
        self.assertAlmostEqual(energies[0], 1)
        self.assertTrue(np.isfinite(errors[0]))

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
