"""Characterization tests recorded before refactoring, at BFEE2 54545d6."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from BFEE2.inputGenerator import inputGenerator
from BFEE2.postTreatment import postTreatment


GOLDEN = Path(__file__).with_name('golden')


def generate(case, folder):
    """Use the original public positional API on a small synthetic system."""
    top, pdb = (str(GOLDEN / name) for name in ('system.parm7', 'system.pdb'))
    args = (str(folder), top, pdb, 'amber', [], 303.5, 'resname ALA', 'resname LIG')
    generator = inputGenerator()
    if case == 'alchemical':
        generator.generateNAMDAlchemicalFiles(
            *args, stratification=[4, 5, 6, 7], doubleWide=True, reEq=True, timestep=1.5)
    else:
        generator.generateNAMDGeometricFiles(
            *args, userProvidedPullingTop=top, userProvidedPullingCoor=pdb,
            MDEngine=case, stratification=[2, 1, 1, 1, 1, 1, 2, 2],
            reflectionBoundary=case == 'namd', timestep=1.5, useOldCv=False)
    return folder / 'BFEE'


def digest(path):
    # All reference outputs are text. Normalize CRLF, but retain configuration
    # whitespace. Ignore only writer metadata, not atoms, cell or FEP flags.
    text = path.read_text(encoding='utf-8')
    if path.suffix == '.top':
        # ParmEd's preamble contains the account, host, command, date and path.
        lines = text.splitlines(keepends=True)
        while lines and (not lines[0].strip() or lines[0].startswith(';')):
            lines.pop(0)
        text = ''.join(lines)
    elif path.suffix == '.xyz':
        count, comment, coordinates = text.split('\n', 2)
        text = count + '\n' + coordinates
    elif path.suffix == '.pdb':
        text = ''.join(line for line in text.splitlines(keepends=True)
                       if not line.startswith(('HEADER', 'TITLE ', 'REMARK')))
    return hashlib.sha256(text.encode('utf-8')).hexdigest()


def post_results(folder):
    post = postTreatment(300, 'namd')
    paths = []
    for i, center in enumerate((0.2, 5, -4, 2, 75, 45, 10, 0.1)):
        path = folder / f'{i}.pmf'
        dx = 0.05 if i in (0, 7) else 1.0
        rows = [(center + j * dx, (i + 1) * j**2 / 10) for j in range(-2, 3)]
        np.savetxt(path, rows)
        paths.append(str(path))
    geo = post.geometricBindingFreeEnergy(paths, [10, .1, .1, .1, .1, .1, 11, 10])
    ti = folder / 'ti.log'
    ti.write_text('lambda=0 dA/dlambda=9\nlambda=0.25 dA/dlambda=2\nlambda=1 dA/dlambda=-3\n')
    results = {'geometric': geo.tolist(), 'ti': post._tiLogFile(ti).tolist()}
    for case, forward, backward in [
            ('fep', [2.5] * 100, [-2.5] * 100),
            ('fep_asymmetric', [1.5, 2.5, 3.0], [-2.0, -2.5, -3.0])]:
        files = []
        for start, end, values in [(0, 1, forward), (1, 0, backward)]:
            path = folder / f'{case}_{start}.fepout'
            samples = ''.join(f'FepEnergy: 0 0 0 0 0 {value}\n' for value in values)
            path.write_text(f'#NEW FEP WINDOW: LAMBDA SET TO {start} LAMBDA2 {end}\n'
                            f'#STARTING COLLECTION\n{samples}#END\n')
            files.append(str(path))
        results[case] = list(post.alchemicalFreeEnergy(*files, jobType='fep'))
    return results


class GoldenTests(unittest.TestCase):
    def test_generated_files(self):
        for case in ('namd', 'gromacs', 'alchemical'):
            with self.subTest(case=case), tempfile.TemporaryDirectory() as tmp:
                root = generate(case, Path(tmp))
                expected = json.loads((GOLDEN / f'{case}.json').read_text())
                files = {p.relative_to(root).as_posix(): p for p in root.rglob('*') if p.is_file()}
                self.assertEqual(set(files), set(expected))
                # Each stage also needs its initially empty simulation output directory.
                stages = {name.split('/')[0] for name in expected if '/' in name}
                directories = {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_dir()}
                self.assertEqual(directories, stages | {f'{stage}/output' for stage in stages})
                for name, path in files.items():
                    with self.subTest(file=name):
                        self.assertEqual(digest(path), expected[name], name)

    def test_post_results(self):
        expected = json.loads((GOLDEN / 'post.json').read_text())
        with tempfile.TemporaryDirectory() as tmp:
            actual = post_results(Path(tmp))
            self.assertEqual(actual.keys(), expected.keys())
            for key, values in actual.items():
                np.testing.assert_allclose(values, expected[key], rtol=1e-10, atol=1e-12, err_msg=key)
