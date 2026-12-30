import logging
import ntpath
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

import numpy as np
from BFEE2.commonTools.fileParser import fileParser, validBox, amberToGromacs
from BFEE2.inputGenerator import inputGenerator, _runVMD, _validateInputs, _writeLigandXYZ
from BFEE2.templates_gromacs.BFEEGromacs import (
    BFEEGromacs, _copyIncludes, generateShellScript, scanGromacsTopologyInclude,
)


class InputGenerationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.generator = inputGenerator()

    def test_vmd_launcher_special_paths(self):
        # Stand-in for vmd.bat (VMD 2.1+) or the Unix vmd script: copy the script
        # named by the fourth argument.
        windows = sys.platform == 'win32'
        launcher = self.root / 'Program Files' / ('vmd.bat' if windows else 'vmd')
        launcher.parent.mkdir()
        launcher.write_text('@copy /y "%~4" launched.txt >nul\n' if windows
                            else '#!/bin/sh\ncp "$4" launched.txt\n')
        launcher.chmod(0o755)
        for name in ('plain', 'with space', 'a&b', 'a^b', 'p%TEMP%q'):
            with self.subTest(directory=name):
                work = self.root / name
                work.mkdir()
                (work / '007.0_solvate.tcl').write_text(name)
                _runVMD(str(launcher), '007.0_solvate.tcl', str(work))
                self.assertEqual((work / 'launched.txt').read_text(), name)

    def test_vmd_batch_launcher_rejects_network_directory(self):
        # The file type is determined before any directory is created.
        for method in (self.generator.generateNAMDAlchemicalFiles,
                       self.generator.generateNAMDGeometricFiles):
            for path, vmd, error in (('//server/share/work', 'vmd.bat', 'network directory'),
                                     ('//server/share/work', 'vmd.exe', 'reached'),
                                     ('D:/work', 'vmd.bat', 'reached')):
                with self.subTest(method=method.__name__, path=path, vmd=vmd), \
                        self.assertRaisesRegex(Exception, error), \
                        patch.object(self.generator, '_determineFileType',
                                     side_effect=RuntimeError('reached')), \
                        patch('BFEE2.inputGenerator.os.path', ntpath):
                    method(path, 'complex.psf', 'complex.pdb', 'charmm', [], 300,
                           'segid A', 'segid B', vmdPath=f'C:/VMD/bin/{vmd}')

    @unittest.skipUnless(shutil.which('sh'), 'Requires a POSIX shell')
    def test_gromacs_shell_paths(self):
        templates = Path(__file__).resolve().parents[1] / 'BFEE2' / 'templates_gromacs'
        paths = dict(MDP_FILE_TEMPLATE='run parameters.mdp', GRO_FILE_TEMPLATE="my ligand's $box.gro",
                     TOP_FILE_TEMPLATE='my complex.top', COLVARS_INPUT_TEMPLATE='my colvars.dat',
                     MIN_MDP_FILE_TEMPLATE='min parameters.mdp', BOX_MODIFIED_GRO_TEMPLATE='large box.gro',
                     MODIFIED_TOP_TEMPLATE='new complex.top', MODIFIED_GRO_TEMPLATE='new complex.gro')
        work = self.root / 'stage with spaces'
        work.mkdir()
        (work / paths['TOP_FILE_TEMPLATE']).write_text('topology')
        shutil.copy(templates / 'find_min_max.awk', work)
        pmfs = []
        for i in range(2, 7):
            name = f'{i:03d} stage'
            paths[f'BASENAME_{i:03d}'] = name
            pmf = self.root / name / 'output' / f'{name}.out.abf1.czar.pmf'
            pmf.parent.mkdir(parents=True)
            pmf.write_text(f'# 1\n# 0 1 2 0\n\n0 5\n{-i} -2\n')
            pmfs.append(pmf)
        # Record each argument on its own line without running a simulation.
        shell = '''gmx_mpi() {
    printf 'arg:%s\\n' "$@"
    if [ "$1" = grompp ] && [ "$3" = "$MDP_FILE" ]; then
        cp 'my colvars.dat' at_grompp.dat
    fi
}
. ./generate.sh
'''
        for template in sorted(templates.glob('*.generate_tpr_sh.template')):
            with self.subTest(template=template.name):
                stage = template.name.split('.')[0]
                colvars = (templates / f'{stage}.colvars.template').read_text()
                config = work / paths['COLVARS_INPUT_TEMPLATE']
                config.write_text(colvars)
                snapshot = work / 'at_grompp.dat'
                snapshot.unlink(missing_ok=True)
                generateShellScript(template.read_text(), str(work / 'generate'), **paths,
                                    NEW_BOX_X_TEMPLATE=3, NEW_BOX_Y_TEMPLATE=4, NEW_BOX_Z_TEMPLATE=5)
                command = [shutil.which('sh'), '-c', shell]
                output = subprocess.check_output(command, cwd=work, universal_newlines=True)
                expected = colvars
                for i in range(2, 7):
                    expected = expected.replace(f'{i:03d}_pmf_argmin', f'{-i:.7f}')
                self.assertEqual(snapshot.read_text().split(), expected.split())
                failed = subprocess.run([shutil.which('sh'), '-c',
                                         'gmx_mpi() { return 7; }; . ./generate.sh'],
                                        cwd=work, capture_output=True)
                self.assertEqual(failed.returncode, 7)
                self.assertNotIn(b'You can now run', failed.stdout)
                if stage == '003':
                    pmfs[0].write_text('0 2\n-9 -1\n')
                    subprocess.check_output(command, cwd=work)
                    self.assertIn('-9.0000000', snapshot.read_text())
                    previous = config.read_bytes()
                    snapshot.unlink()
                    for bad in (None, '', '# 1\n', '# 0 1 3 0\n0 1\n1 2\n', '0 NaN\n',
                                '# 0 1 2 0\n0.5 1\n1.5 NaN -2\n'):
                        if bad is None:
                            pmfs[0].unlink()
                        else:
                            pmfs[0].write_text(bad)
                        result = subprocess.run(command, cwd=work, capture_output=True)
                        self.assertNotEqual(result.returncode, 0)
                        self.assertFalse(snapshot.exists())
                        self.assertEqual(config.read_bytes(), previous)
                    pmfs[0].write_text('0 5\n-2 -2\n')
                args = [s[4:] for s in output.splitlines() if s.startswith('arg:')]
                self.assertIn(paths['GRO_FILE_TEMPLATE'], args)
                self.assertIn(paths['MDP_FILE_TEMPLATE'], args)
                if stage == '000':
                    self.assertEqual(args[args.index('-po') + 1], work.name + '.new.mdp')
                if template.name.startswith('007_eq.'):
                    self.assertEqual((work / paths['MODIFIED_TOP_TEMPLATE']).read_text(), 'topology')
                    for key in ('MODIFIED_TOP_TEMPLATE', 'MODIFIED_GRO_TEMPLATE',
                                'MIN_MDP_FILE_TEMPLATE', 'BOX_MODIFIED_GRO_TEMPLATE'):
                        self.assertIn(paths[key], args)
                else:
                    self.assertIn(paths['TOP_FILE_TEMPLATE'], args)

    def test_preflight(self):
        gen = self.generator
        for generate, n in [(gen.generateNAMDAlchemicalFiles, 4), (gen.generateNAMDGeometricFiles, 8)]:
            args = (str(self.root), 'a.psf', 'a.pdb', 'charmm')
            with self.assertRaisesRegex(ValueError, 'Duplicate'):
                generate(*args, ['x/a.prm', 'y/a.prm'], 300, 'all', 'all')
            for value in (0, -1, 1.5, True):
                with self.subTest(n=n, value=value), self.assertRaisesRegex(ValueError, 'positive integer'):
                    generate(*args, [], 300, 'all', 'all', stratification=[1, value] + [1] * (n-2))
        with self.assertRaisesRegex(ValueError, 'membrane'):
            gen.generateNAMDAlchemicalFiles(str(self.root), 'a.parm7', 'a.pdb', 'amber', [],
                                            300, 'all', 'all', membraneProtein=True)
        for engine in ('namd', 'gromacs'):
            for rmsd in (True, False):
                with self.subTest(engine=engine, rmsd=rmsd), self.assertRaisesRegex(ValueError, 'temporarily disabled'):
                    gen.generateNAMDGeometricFiles(
                        str(self.root), 'a.parm7', 'a.pdb', 'amber', [], 300, 'all', 'all',
                        membraneProtein=True, considerRMSDCV=rmsd, MDEngine=engine,
                        selectionMembrane='resname LIP', userProvidedPullingTop='large.parm7',
                        userProvidedPullingCoor='large.pdb')
        self.assertFalse((self.root / 'BFEE').exists())
        _validateInputs('amber', [], [1, 1, 1, 0], [True, True, True, False])

    def test_amber_compound_strip_and_alchemical_instructions(self):
        golden = Path(__file__).with_name('golden')
        top, pdb = (str(golden / name) for name in ('system.parm7', 'system.pdb'))
        for mode, selection, mask, count in [('lambdaABF', 'resname ALA and name CA', ':1', 14),
                                              ('fep_doubleWide', 'resname ALA or resname LIP', ':1,2,5', 10)]:
            with self.subTest(mode=mode):
                folder = self.root / mode
                folder.mkdir()
                self.generator.generateNAMDAlchemicalFiles(
                    str(folder), top, pdb, 'amber', [], 300, selection, 'index 7:9',
                    useLambdaABF=mode == 'lambdaABF', doubleWide=mode != 'lambdaABF', reEq=True)
                out = folder / 'BFEE'
                self.assertIn(f'strip {mask} ', (out / '002.3.1_removeProtein.cpptraj').read_text())
                for name in ('ligandOnly.pdb', 'fep_ligandOnly.pdb'):
                    self.assertEqual(len(fileParser(str(out / name)).uObject.atoms), count)
                ndx = (out / 'ligandOnly.ndx').read_text().split(']')[1].split()
                self.assertEqual(ndx, ['6', '8'] if mask == ':1' else ['4', '6'])
                readme = (out / 'Readme.txt').read_text()
                for name in ('000_eq/000.1_eq2_re-eq.conf', f'001_MoleculeBound/001_{mode}.conf',
                             f'003_MoleculeUnbound/003_{mode}.conf'):
                    self.assertIn(name, readme)
                    self.assertTrue((out / name).is_file())

    def test_amber_step8_remaps_ligand_indices(self):
        golden = Path(__file__).with_name('golden')
        top, pdb = (str(golden / name) for name in ('system.parm7', 'system.pdb'))
        self.generator.generateNAMDGeometricFiles(
            str(self.root), top, pdb, 'amber', [], 300, 'resname ALA and name CA', 'index 7:9',
            userProvidedPullingTop=top, userProvidedPullingCoor=pdb)
        out = self.root / 'BFEE/008_RMSDUnbound'
        self.assertIn('strip :1 ', (out / '008.0.1_removeProtein.cpptraj').read_text())
        atoms = fileParser(str(out / 'ligandOnly.pdb')).uObject.atoms
        self.assertNotIn('ALA', atoms.resnames)
        self.assertEqual((out / 'ligandOnly.ndx').read_text().split(']')[1].split(), ['6', '8'])

    def test_lddm_overrides_incompatible_options(self):
        golden = Path(__file__).with_name('golden')
        top, pdb = (str(golden / name) for name in ('system.parm7', 'system.pdb'))
        conflicts = dict(doubleWide=False, reEq=False, considerRMSDCV=True,
                         useLambdaABF=True, minBeforeSample=True, stratification=[4, 0, 6, 0])
        for case, options in [('defaults', {}), ('conflicts', conflicts)]:
            with self.subTest(case=case):
                folder = self.root / case
                folder.mkdir()
                self.generator.generateNAMDAlchemicalFiles(
                    str(folder), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG',
                    useLDDM=True, **options)
                out = folder / 'BFEE'
                self.assertTrue((out / '000_eq/000.1_eq2_re-eq.conf').is_file())
                self.assertTrue((out / '000_eq/colvars2.in').is_file())
                bound = out / '001_MoleculeBound/001_fep_doubleWide.conf'
                self.assertIn('source ./fep_lddm.tcl', bound.read_text())
                self.assertTrue((out / '003_MoleculeUnbound/003_fep_doubleWide.conf').is_file())
                self.assertFalse((out / '002_RestraintBound').exists())
                self.assertFalse((out / '004_RestraintUnbound').exists())

    def amber_membrane_files(self):
        import parmed as pmd
        system = pmd.Structure()
        kind = pmd.AtomType('CT', 1, 12., 6)
        kind.set_lj_params(.1, 1.5)
        bond = pmd.BondType(100, 1.5)
        system.bond_types.append(bond)
        system.bond_types.claim()
        # Solvent before the ligand makes both its atom and residue numbers change.
        residues = [('ALA', 'CA CB'), ('LIP', 'P N'), ('WAT', 'O H1 H2'),
                    ('LIG', 'C1 H1 C2'), ('LIP', 'P N'), ('NA', 'NA'), ('WAT', 'O H1 H2')]
        for i, (res, names) in enumerate(residues, 1):
            for j, name in enumerate(names.split()):
                atom = pmd.Atom(name=name, atomic_number=6, type='CT', mass=12.)
                atom.atom_type = kind
                system.add_atom(atom, res, i)
                if j:
                    system.bonds.append(pmd.Bond(system.atoms[-j-1], atom, type=bond))
        system.coordinates = np.array([[i, i % 3, i % 4] for i in range(len(system.atoms))], dtype=float)
        system.box = [30, 30, 30, 90, 90, 90]
        top, pdb = (str(self.root / name) for name in ('system.parm7', 'system.pdb'))
        system.save(top, format='amber')
        system.save(pdb)
        return top, pdb

    # Exercise the dormant implementation without enabling it for normal callers.
    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_step8(self):
        top, pdb = self.amber_membrane_files()
        for engine in ('namd', 'gromacs'):
            folder = self.root / engine
            folder.mkdir()
            self.generator.generateNAMDGeometricFiles(
                str(folder), top, pdb, 'amber', [], 300, 'resid 1', 'resid 4',
                userProvidedPullingTop=top, userProvidedPullingCoor=pdb, MDEngine=engine,
                membraneProtein=True, selectionMembrane='resname LIP and name P')
            out = folder / 'BFEE' / '008_RMSDUnbound'
            script = out / '008.0.1_removeProtein.cpptraj'
            self.assertIn('strip :1-2,5 parmout ./ligandOnly.parm7', script.read_text())
            self.assertEqual((out / 'ligandOnly.ndx').read_text().split(), ['[', 'ligand', ']', '4', '6'])
            reference = np.loadtxt(out / 'ligandOnly.xyz', skiprows=2, usecols=(1, 2, 3))
            atoms = fileParser(str(out / 'ligandOnly.pdb')).uObject.atoms
            self.assertEqual(list(atoms.residues.resnames), ['WAT', 'LIG', 'NA', 'WAT'])
            np.testing.assert_allclose(reference, atoms.positions, atol=1e-4)
            suffix = 'in' if engine == 'namd' else 'dat'
            self.assertIn('./ligandOnly.xyz', (out / f'colvars_1.{suffix}').read_text())
            readme = (out.parent / 'Readme.txt').read_text()
            self.assertIn(script.name, readme)
            if engine == 'gromacs':
                self.assertRegex((out / '008.2_eq.mdp').read_text(), r'pcoupltype\s*= isotropic')
                self.assertNotIn('.conf', readme)
                self.assertIn('008.3_abf.mdp', readme)
                for mdp in out.parent.rglob('*.mdp'):
                    text = mdp.read_text()
                    if mdp.name.endswith('_min.mdp') or mdp.name == '008.2_eq.mdp':
                        self.assertNotIn('colvars-active', text)
                        continue
                    self.assertIn('colvars-active = yes', text)
                    cv = text.split('colvars-configfile = ')[1].split()[0]
                    self.assertTrue((mdp.parent / cv).is_file(), mdp)
                    if '_abf' in mdp.name:
                        self.assertEqual(cv, 'colvars_1.dat')
            else:
                self.assertIn('008.1_eq.conf', readme)
                cell = [row.split()[1:] for row in (out / '008.1_eq.conf').read_text().splitlines()
                        if row.startswith('cellBasisVector')]
                np.testing.assert_allclose(np.array(cell, dtype=float), np.eye(3)*30)
            if shutil.which('cpptraj'):
                subprocess.run(['cpptraj', '-i', script.name], cwd=out, check=True)
                actual = fileParser(str(out / 'ligandOnly.parm7'), str(out / 'ligandOnly.pdb')).uObject.atoms
                self.assertEqual(list(actual.names), list(atoms.names))
                np.testing.assert_allclose(reference, actual.positions, atol=1e-3)
                if engine == 'gromacs':
                    subprocess.run([sys.executable, '008.0.2_genGromacsTop.py'], cwd=out, check=True)
                    gro = fileParser(str(out / 'ligandOnly_gmx.gro')).uObject.atoms
                    self.assertEqual(list(gro.names), list(atoms.names))
                    np.testing.assert_allclose(gro.positions - gro.positions[0],
                                               reference - reference[0], atol=0.011)
                    self.assertTrue((out / 'ligandOnly_gmx.top').is_file())

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_coordinate_selection(self):
        top, pdb = self.amber_membrane_files()
        self.generator.generateNAMDGeometricFiles(
            str(self.root), top, pdb, 'amber', [], 300, 'resname ALA and prop x > -1',
            'resname LIG and prop x > 0.5', selectionRef='resname ALA and prop x >= 0',
            userProvidedPullingTop=top, userProvidedPullingCoor=pdb,
            membraneProtein=True, selectionMembrane='resname LIP')
        base = self.root / 'BFEE'
        bound = (base / 'complex.ndx').read_text().split('[ ligand ]')[1].split('[')[0]
        unbound = (base / '008_RMSDUnbound' / 'ligandOnly.ndx').read_text().split('[ ligand ]')[1]
        self.assertEqual(bound.split(), ['8', '10'])
        self.assertEqual(unbound.split(), ['4', '6'])

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_large_box_indices(self):
        import parmed as pmd
        top, pdb = self.amber_membrane_files()
        large = pmd.load_file(top, xyz=pdb)
        large.strip(':3')  # Remove water before ligand, changing only its indices.
        large.box = [35, 40, 65, 90, 90, 90]
        lt, lp = (str(self.root / name) for name in ('large.parm7', 'large.pdb'))
        large.save(lt, format='amber')
        large.save(lp)
        # A positional selection may identify different residues in each topology.
        self.generator.generateNAMDGeometricFiles(
            str(self.root), top, pdb, 'amber', [], 300, 'resid 1', 'resid 4',
            userProvidedPullingTop=lt, userProvidedPullingCoor=lp,
            membraneProtein=True, selectionMembrane='resname LIP')
        self.assertTrue((self.root / 'BFEE' / '007_r' / 'complex_largeBox.ndx').exists())
        for engine in ('namd', 'gromacs'):
            folder = self.root / engine
            folder.mkdir()
            self.generator.generateNAMDGeometricFiles(
                str(folder), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG',
                userProvidedPullingTop=lt, userProvidedPullingCoor=lp, MDEngine=engine,
                membraneProtein=True, selectionMembrane='resname LIP', GaWTM=engine == 'namd')
            stage = folder / 'BFEE' / '007_r'
            self.assertEqual((stage / 'complex_largeBox.ndx').read_text().split('[ ligand ]')[1].split('[')[0].split(), ['5', '7'])
            for cv in stage.glob('colvars_*'):
                self.assertIn('./complex_largeBox.ndx', cv.read_text())
            if engine == 'namd':
                self.assertIn('cellBasisVector3    0.0 0.0 65.0', (stage / '007.1_eq.conf').read_text())

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_restart_periodic_selection(self):
        import parmed as pmd
        top, pdb = self.amber_membrane_files()
        system = pmd.load_file(top, xyz=pdb)
        xyz = system.coordinates.copy()
        xyz[[0, 2, 10]] = [[0, 0, 0], [29, 0, 0], [1, 0, 0]]
        system.coordinates = xyz
        rst = str(self.root / 'system.rst7')
        system.save(rst, format='rst7')
        self.generator.generateNAMDGeometricFiles(
            str(self.root), top, rst, 'amber', [], 300, 'resname ALA', 'resname LIG',
            userProvidedPullingTop=top, userProvidedPullingCoor=rst,
            membraneProtein=True, selectionMembrane='resname LIP and around 2.0 (name CA)')
        out = self.root / 'BFEE' / '008_RMSDUnbound'
        self.assertIn('strip :1-2,5 ', (out / '008.0.1_removeProtein.cpptraj').read_text())

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_gromacs_windows(self):
        top, pdb = self.amber_membrane_files()
        self.generator.generateNAMDGeometricFiles(
            str(self.root), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG',
            userProvidedPullingTop=top, userProvidedPullingCoor=pdb, MDEngine='gromacs',
            membraneProtein=True, selectionMembrane='resname LIP', reflectionBoundary=False,
            stratification=[2, 1, 1, 1, 1, 1, 1, 2])
        for stage in ('001_RMSDBound', '008_RMSDUnbound'):
            for window, side in [(1, 'upper'), (2, 'lower')]:
                text = (self.root / 'BFEE' / stage / f'colvars_{window}.dat').read_text()
                values = dict(row.split() for row in text.splitlines() if len(row.split()) == 2)
                self.assertEqual(float(values['width']), 0.005)
                self.assertEqual(float(values['extendedFluctuation']), 0.005)
                self.assertEqual(float(values[side + 'boundary']), 0.15)
                self.assertEqual(float(values[side + 'Walls']), 0.15)

    def test_legacy_explicit_box_lengths(self):
        top, pdb = self.amber_membrane_files()
        prefix = str(self.root / 'converted')
        amberToGromacs(top, pdb, [35, 40, 45], prefix)
        np.testing.assert_allclose(fileParser(prefix + '.gro').uObject.dimensions, [35, 40, 45, 90, 90, 90])

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_no_rmsd(self):
        import parmed as pmd
        top, pdb = self.amber_membrane_files()
        system = pmd.load_file(top, xyz=pdb)
        system.box = [40, 50, 80, 90, 90, 90]
        xyz = system.coordinates.copy()
        xyz[:, [0, 1]] = xyz[:, [1, 0]]  # separation close to Y
        system.coordinates = xyz
        system.save(pdb, overwrite=True)
        for engine in ('namd', 'gromacs'):
            folder = self.root / engine
            folder.mkdir()
            self.generator.generateNAMDGeometricFiles(
                str(folder), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG',
                userProvidedPullingTop=top, userProvidedPullingCoor=pdb, MDEngine=engine,
                membraneProtein=True, considerRMSDCV=False)
            base = folder / 'BFEE'
            self.assertFalse((base / '008_RMSDUnbound').exists())
            self.assertFalse((base / '001_RMSDBound').exists())
            for name in ('complex.pdb', '007_r/complex_largeBox.pdb'):
                u = fileParser(str(base / name)).uObject
                np.testing.assert_allclose(u.dimensions[:3], [50, 40, 80])
                np.testing.assert_allclose(u.atoms.positions[:, 2] - u.atoms.positions[0, 2],
                                           xyz[:, 2] - xyz[0, 2], atol=0.001)
            if engine == 'gromacs':
                self.assertNotIn('.conf', (base / 'Readme.txt').read_text())
                mdps = list(base.rglob('*_abf.mdp'))
                self.assertEqual(len(mdps), 6)
                for mdp in mdps:
                    self.assertIn('colvars-configfile = colvars_1.dat', mdp.read_text())
                    self.assertTrue((mdp.parent / 'colvars_1.dat').is_file())

    def test_rmsd_windows_are_equal_width(self):
        top, pdb = self.amber_membrane_files()
        for engine in ('namd', 'gromacs'):
            folder = self.root / engine
            folder.mkdir()
            self.generator.generateNAMDGeometricFiles(
                str(folder), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG',
                userProvidedPullingTop=top, userProvidedPullingCoor=pdb, MDEngine=engine,
                reflectionBoundary=False, stratification=[8, 1, 1, 1, 1, 1, 1, 8])
            for stage in ('001_RMSDBound', '008_RMSDUnbound'):
                edge = 0.0
                for i in range(1, 9):
                    suffix = 'in' if engine == 'namd' else 'dat'
                    text = (folder / 'BFEE' / stage / f'colvars_{i}.{suffix}').read_text()
                    values = dict(row.split() for row in text.splitlines() if len(row.split()) == 2)
                    self.assertEqual(float(values['lowerboundary']), edge)
                    self.assertEqual(float(values['lowerWalls']), edge)
                    end = float(values['upperboundary'])
                    self.assertEqual(float(values['upperWalls']), end)
                    for key in ('upperWallConstant', 'lowerWallConstant'):
                        self.assertAlmostEqual(float(values[key]), 0.2 if engine == 'namd' else 0.2 * 4.184)
                    self.assertAlmostEqual(end - edge, 0.375 if engine == 'namd' else 0.0375)
                    self.assertEqual(float(values['width']), 0.05 if engine == 'namd' else 0.005)
                    edge = end
                self.assertEqual(edge, 3.0 if engine == 'namd' else 0.3)

    def test_rmsd_window_count_not_capped_by_bins(self):
        top, pdb = self.amber_membrane_files()
        for engine, suffix, span in [('namd', 'in', 3.0), ('gromacs', 'dat', 0.3)]:
            for reflect in (False, True):
                folder = self.root / f'{engine}_{reflect}'
                folder.mkdir()
                self.generator.generateNAMDGeometricFiles(
                    str(folder), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG',
                    userProvidedPullingTop=top, userProvidedPullingCoor=pdb, MDEngine=engine,
                    reflectionBoundary=reflect, stratification=[61, 1, 1, 1, 1, 1, 1, 62])
                for stage, count in [('001_RMSDBound', 61), ('008_RMSDUnbound', 62)]:
                    stageDir = folder / 'BFEE' / stage
                    self.assertEqual(len(list(stageDir.glob(f'colvars_*.{suffix}'))), count)
                    for i in range(1, count + 1):
                        text = (stageDir / f'colvars_{i}.{suffix}').read_text()
                        values = dict(row.split() for row in text.splitlines() if len(row.split()) == 2)
                        self.assertAlmostEqual(float(values['lowerboundary']), span * (i - 1) / count)
                        self.assertAlmostEqual(float(values['upperboundary']), span * i / count)
                        if reflect:
                            self.assertEqual(values['reflectingLowerboundary'], 'on')
                            self.assertEqual(values['reflectingUpperboundary'], 'on')
                            self.assertNotIn('harmonicWalls', text)
                        else:
                            self.assertNotIn('reflectingLowerboundary', values)
                            self.assertNotIn('reflectingUpperboundary', values)
                            self.assertEqual(values['lowerWalls'], values['lowerboundary'])
                            self.assertEqual(values['upperWalls'], values['upperboundary'])

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_large_box_required(self):
        top, pdb = self.amber_membrane_files()
        for engine in ('namd', 'gromacs'):
            for lt, lp in [('', ''), (top, ''), ('', pdb)]:
                with self.assertRaisesRegex(ValueError, 'large box files'):
                    self.generator.generateNAMDGeometricFiles(
                        str(self.root), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG',
                        membraneProtein=True, selectionMembrane='resname LIP', MDEngine=engine,
                        userProvidedPullingTop=lt, userProvidedPullingCoor=lp)
                self.assertFalse((self.root / 'BFEE').exists())

    def test_identical_residue_copies(self):
        import parmed as pmd
        top, pdb = self.amber_membrane_files()
        large = pmd.load_file(top, xyz=pdb)
        large.strip(':2-4')  # second LIP now has the same resid as the first LIP
        lt, lp = (str(self.root / name) for name in ('large.parm7', 'large.pdb'))
        large.save(lt, format='amber')
        large.save(lp)
        original = fileParser(top, pdb)
        current = fileParser(lt, lp)
        self.assertEqual(current.fixedSelection('resid 2'), 'index 2:3')
        self.assertEqual(current.fixedSelection('resid 2', original), 'index 2:3')
        self.assertEqual(current.fixedSelection('resid 2', match=original), 'index 2:3')

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_membrane_gamma_mismatch_does_not_block_rotation(self):
        import parmed as pmd
        top, pdb = self.amber_membrane_files()
        system = pmd.load_file(top, xyz=pdb)
        large = str(self.root / 'large.pdb')
        system.box = [40, 40, 60, 90, 90, 120]
        system.save(large)
        kwargs = dict(userProvidedPullingTop=top, userProvidedPullingCoor=large,
                      membraneProtein=True, selectionMembrane='resname LIP')
        xyz = system.coordinates.copy()
        xyz[7:10] += xyz[:2].mean(0) - xyz[7:10].mean(0) + np.array([0, -10, 0])
        system.coordinates = xyz
        system.box = [40, 40, 60, 90, 90, 90]
        along_y = str(self.root / 'along_y.pdb')
        system.save(along_y)
        for engine in ('namd', 'gromacs'):
            folder = self.root / engine
            folder.mkdir()
            self.generator.generateNAMDGeometricFiles(
                str(folder), top, along_y, 'amber', [], 300, 'resname ALA', 'resname LIG',
                MDEngine=engine, **kwargs)
            self.assertTrue((folder / 'BFEE' / '008_RMSDUnbound' / 'ligandOnly.xyz').exists())
        self.generator.generateNAMDGeometricFiles(
            str(self.root), top, pdb, 'amber', [], 300, 'resname ALA', 'resname LIG', **kwargs)
        self.assertTrue((self.root / 'BFEE' / '008_RMSDUnbound' / 'ligandOnly.xyz').exists())

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_common_rotation(self):
        import parmed as pmd
        top, pdb = self.amber_membrane_files()
        system = pmd.load_file(top, xyz=pdb)
        for degrees in (29, 32):
            angle = np.radians(degrees)
            xyz = system.coordinates.copy()
            xyz[7:10] += xyz[:2].mean(0) - xyz[7:10].mean(0) + 10*np.array([np.sin(angle), -np.cos(angle), 0])
            system.coordinates = xyz
            system.save(str(self.root / f'{degrees}.pdb'))
        self.generator.generateNAMDGeometricFiles(
            str(self.root), top, str(self.root / '29.pdb'), 'amber', [], 300, 'resname ALA', 'resname LIG',
            userProvidedPullingTop=top, userProvidedPullingCoor=str(self.root / '32.pdb'),
            membraneProtein=True, selectionMembrane='resname LIP')
        base = self.root / 'BFEE'
        angles = [fileParser(str(base / name)).measurePolarAngles('resname ALA', 'resname LIG')
                  for name in ('complex.pdb', '007_r/complex_largeBox.pdb')]
        np.testing.assert_allclose(angles[0], angles[1], atol=4)

    @patch('BFEE2.inputGenerator._AMBER_MEMBRANE_GEOMETRY_ENABLED', True)
    def test_amber_membrane_invalid_selection(self):
        top, pdb = self.amber_membrane_files()
        for selection, message in [('', 'membrane selection'), ('resname ABC', 'Empty membrane'), ('resname LIG', 'ligand residue')]:
            with self.assertRaisesRegex(ValueError, message):
                self.generator.generateNAMDGeometricFiles(
                    str(self.root), top, pdb, 'amber', [], 300, 'resid 1', 'resid 4',
                    membraneProtein=True, selectionMembrane=selection)
            self.assertFalse((self.root / 'BFEE').exists())

    def test_invalid_gromacs_timestep(self):
        for dt in (0, -1, np.nan, np.inf):
            with self.subTest(dt=dt), self.assertRaisesRegex(ValueError, 'timestep'):
                self.generator.generateNAMDGeometricFiles(
                    str(self.root), 'a.psf', 'a.pdb', 'charmm', [], 300, 'all', 'all',
                    timestep=dt, MDEngine='gromacs')
            self.assertFalse((self.root / 'BFEE').exists())

    def test_gromacs_harmonic_force_constants(self):
        harmonic = self.generator.cTemplate.cvHarmonicTemplate
        for cv in ('eulerTheta', 'eulerPhi', 'eulerPsi', 'polarTheta', 'polarPhi'):
            with self.subTest(cv=cv):
                block = harmonic(cv, 0.1, 0, unit='gromacs')
                self.assertRegex(block, r'forceConstant\s+0\.4184\s')
                self.assertRegex(harmonic(cv, 0.1, 0), r'forceConstant\s+0\.1\s')
        for cv in ('RMSD', 'r'):
            with self.subTest(cv=cv):
                self.assertRegex(harmonic(cv, 10, 0, unit='gromacs'), r'forceConstant\s+4184\.0\s')

    def test_mdp_timestep(self):
        self.generator._makeDirectories(self.root)
        self.generator._generateGeometricGromacsConfig(self.root, 'charmm', 300, timestep=1.5)
        dynamics = [p for p in self.root.rglob('*.mdp') if not p.name.endswith('_min.mdp')]
        self.assertEqual(len(dynamics), 11)
        for path in dynamics:
            self.assertRegex(path.read_text(), r'(?m)^dt\s*=\s*0\.0015\s*$')

    def test_local_includes(self):
        sub = self.root / 'sub'
        sub.mkdir()
        top = self.root / 'main.top'
        top.write_text('#include "sub/a.itp"\n#include <system.ff/file.itp>\n')
        (sub / 'a.itp').write_text('# include "../b.itp"\n#include "../main.top"\n')
        (self.root / 'b.itp').write_text('#include "sub/a.itp"\n')
        includes = scanGromacsTopologyInclude(top)
        self.assertEqual(includes[1], ['sub/a.itp', 'b.itp'])
        dest = self.root / 'output'
        _copyIncludes(includes, dest)
        for name in includes[1]:
            self.assertEqual((dest / name).read_bytes(), (self.root / name).read_bytes())
        (sub / 'a.itp').write_text('#ifdef OPTIONAL\n#include "../../optional.itp"\n#endif\n')
        self.assertEqual(scanGromacsTopologyInclude(top)[1], ['sub/a.itp'])
        (sub / 'a.itp').write_text('#include "../b.itp"\n')
        with self.assertRaises(ValueError):
            scanGromacsTopologyInclude(sub / 'a.itp')
        with self.assertRaises(ValueError):
            _copyIncludes(([top], ['../escape.itp']), dest)
        self.assertFalse((self.root / 'escape.itp').exists())

    def pdb(self):
        path = self.root / 'complex.pdb'
        path.write_text('CRYST1   20.000   21.000   22.000  90.00  90.00  80.00 P 1           1\n'
                        'ATOM      1  C   LIG A   1       1.000   2.000   3.000  1.00  0.00           C\n'
                        'ATOM      2  N   LIG A   1       4.000   6.000   8.000  1.00  0.00           N\nEND\n')
        return str(path)

    def test_single_frame_pdb_released(self):
        path = Path(self.pdb())
        parser = fileParser(str(path))
        positions = parser.uObject.atoms.positions.copy()
        path.unlink()
        np.testing.assert_allclose(parser.uObject.trajectory[0].positions, positions)
        np.testing.assert_allclose(parser.uObject.dimensions, [20, 21, 22, 90, 90, 80])

    def test_rotation_preserves_periodic_cell(self):
        from MDAnalysis.lib.mdamath import triclinic_vectors
        parser = fileParser(self.pdb())
        for angles in ([90, 90, 90], [75, 80, 95]):
            box = np.array([20, 21, 22, *angles], dtype=float)
            a, b, c = triclinic_vectors(box)
            parser.uObject.atoms.positions = [np.zeros(3), c]
            rotated = parser.rotateForGromacs(box)
            xyz = parser.uObject.atoms.positions
            np.testing.assert_allclose(xyz[1] - xyz[0], -triclinic_vectors(rotated)[1], atol=1e-5)
            np.testing.assert_allclose(rotated[:3], [20, 22, 21])
            np.testing.assert_allclose(parser.uObject.dimensions, rotated)

    def test_conversion_and_xyz(self):
        parser = fileParser(self.pdb())
        original = parser.originalBox('complex.pdb')
        parser.uObject.dimensions = None
        np.testing.assert_allclose(parser.centerForGromacs(original), [20, 21, 22, 90, 90, 80])
        self.assertFalse(validBox([1, 2, 3, 0, 90, 90]))
        parser.uObject.dimensions = None
        np.testing.assert_allclose(parser.centerForGromacs(), [3, 4, 5, 90, 90, 90])
        _writeLigandXYZ(parser, self.root, False, 'charmm', 'unused', None)
        self.assertTrue((self.root / 'ligandOnly.xyz').is_file())

    def test_native_mixed_formats(self):
        top = self.root / 'a.top'
        top.write_text('; synthetic\n')
        gro = self.root / 'ligand.gro'
        gro.write_text('test\n    2\n    1LIG      C    1   0.100   0.200   0.300\n'
                       '    1LIG      N    2   0.400   0.600   0.800\n   2.30000   2.40000   2.50000\n')
        logger = logging.getLogger()
        self.addCleanup(setattr, logger, 'handlers', logger.handlers.copy())
        self.addCleanup(logger.setLevel, logger.level)
        pdb = self.pdb()
        native = BFEEGromacs(pdb, str(top), str(gro), str(top), str(self.root / 'out'),
                              structureFormat='PDB', ligandOnlyStructureFileFormat='GRO')
        Path(pdb).unlink()
        np.testing.assert_allclose(native.system.dimensions, [20, 21, 22, 90, 90, 80])
        np.testing.assert_allclose(native.ligandOnlySystem.dimensions, [23, 24, 25, 90, 90, 90])
        legacy = BFEEGromacs(str(gro), str(top), str(gro), str(top), str(self.root / 'legacy'),
                             structureFormat='GRO')
        np.testing.assert_allclose(legacy.ligandOnlySystem.dimensions, native.ligandOnlySystem.dimensions)
