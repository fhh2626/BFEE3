"""Validate the two BFEE distribution pairs before either can be published."""

import configparser
import os
import re
import runpy
import tarfile
import zipfile
from email.parser import BytesParser
from pathlib import Path

from packaging.requirements import Requirement


def check_metadata(data, project, version):
    metadata = BytesParser().parsebytes(data, headersonly=True)
    if metadata['Name'].lower() != project or metadata['Version'] != version:
        raise ValueError(f'Expected {project} {version}, got {metadata["Name"]} {metadata["Version"]}')
    if project == 'bfee3':
        requirements = [Requirement(r) for r in metadata.get_all('Requires-Dist', [])]
        if requirements != [Requirement(f'bfee2>={version}')]:
            raise ValueError(f'The alias must require bfee2>={version}, got {requirements}')


def check_dist(project, version):
    directory = Path('dist') / project
    base = f'{project}-{version}'
    wheel = directory / f'{base}-py3-none-any.whl'
    source = directory / f'{base}.tar.gz'
    if set(directory.iterdir()) != {wheel, source}:
        raise ValueError(f'Expected exactly {wheel} and {source}')
    with tarfile.open(source) as archive:
        check_metadata(archive.extractfile(f'{base}/PKG-INFO').read(), project, version)
    with zipfile.ZipFile(wheel) as archive:
        check_metadata(archive.read(f'{base}.dist-info/METADATA'), project, version)
        files = set(archive.namelist())
        if project == 'bfee3':
            if any(not name.startswith(f'{base}.dist-info/') for name in files):
                raise ValueError('bfee3 must not own code or launcher scripts')
        else:
            scripts = {f'{base}.data/scripts/BFEE{i}Gui.py' for i in (2, 3)}
            required = scripts | {'BFEE2/launcher.py'}
            for path in Path('BFEE2').rglob('*'):
                if path.is_file() and path.suffix in {'.qss', '.png', '.pdf', '.tcl', '.awk', '.template', '.txt'}:
                    required.add(path.as_posix())
            if missing := required - files:
                raise ValueError(f'Files missing from wheel: {sorted(missing)}')
            entry_points = configparser.ConfigParser()
            entry_points.read_string(archive.read(f'{base}.dist-info/entry_points.txt').decode())
            commands = dict(entry_points['console_scripts'])
            expected = dict.fromkeys(('bfee2', 'bfee3', 'bfee2gui', 'bfee3gui'), 'BFEE2.launcher:main')
            if commands != expected:
                raise ValueError(f'Expected console scripts {expected}, got {commands}')
            # pip rewrites #!python, but leaves other interpreters untouched.
            for script in scripts:
                header = archive.read(script).partition(b'\n')[0]
                if header not in (b'#!python', b'#!python\r', b'#!/usr/bin/env python3'):
                    raise ValueError(f'Invalid launcher interpreter in {script}: {header!r}')
    print(f'Checked {wheel} and {source}')


if __name__ == '__main__':
    version = runpy.run_path('BFEE2/version.py')['__VERSION__']
    if not re.fullmatch(r'[0-9]+\.[0-9]+\.[0-9]+(?:\.post[0-9]+)?', version):
        raise ValueError(f'Not a stable BFEE release: {version}')
    if os.environ.get('GITHUB_EVENT_NAME') == 'release':
        if os.environ['RELEASE_TAG'] not in {version, f'v{version}'}:
            raise ValueError(f'Release tag must be {version} or v{version}')
    for project in ('bfee2', 'bfee3'):
        check_dist(project, version)
