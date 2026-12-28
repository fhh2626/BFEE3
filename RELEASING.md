# Releasing BFEE

Publishing a stable GitHub Release or promoting a prerelease to stable in
`fhh2626/BFEE3` triggers the `released` event and starts
[Release BFEE](.github/workflows/release.yml). A branch push, a tag push alone,
or **Run workflow** does not publish packages.

## One-time setup

1. Merge the workflow and `.github/scripts/check_release.py` into `main` before
   creating a release tag. Enable GitHub Actions. Protect `main` and release tags
   against unreviewed changes and restrict tag creation to release maintainers.
2. In GitHub **Settings > Environments**, create `pypi`. Restrict deployments to
   release tags (for example, tag patterns `*.*.*` and `v*.*.*`, no branches).
   If you set required reviewers, publication waits for their approval.
3. In each PyPI project's **Publishing** settings, add a GitHub Trusted Publisher:
   [bfee2](https://pypi.org/manage/project/bfee2/settings/publishing/) and
   [bfee3](https://pypi.org/manage/project/bfee3/settings/publishing/).
   Use owner `fhh2626`, repository `BFEE3`, workflow filename `release.yml` and
   environment `pypi` for both. No PyPI API token is needed.
4. Before publishing 3.2.3, submit the updated `recipe/meta.yaml`,
   `recipe/check_install.py` and `conda-forge.yml` from a fork to
   [bfee2-feedstock](https://github.com/conda-forge/bfee2-feedstock). Request
   a rerender if needed and merge the initial PR after CI passes. The bot must
   see `bot.automerge: version` and `bot.version_updates.sources: [pypi]` on the
   feedstock default branch. Do not push release branches directly to conda-forge.

## Each release

1. Set `__VERSION__` in `BFEE2/version.py` and the version and `bfee2>=...`
   requirement in `alias/bfee3/pyproject.toml` to the same release, e.g. `3.2.3`.
   For dependency or resource changes, update the feedstock tests and recipe
   before releasing. All GUI commands and scripts belong to `bfee2`. Keep
   `console_scripts` in `setup.cfg` and `entry_points` in the recipe identical.
2. Run **Actions > Release BFEE > Run workflow** on the candidate branch.
   The dry run builds both sdists and wheels, validates them, tests the installed
   wheels and saves the four files as `bfee-distributions` for 30 days.
   This tests the installed launchers without opening Qt. It does not install
   external MD tools such as `cpptraj`.
3. Merge into `main`. Create a tag at that commit and publish a new GitHub
   Release with the exact version or a single `v` prefix. Stable `X.Y.Z` and
   `X.Y.Z.postN` versions are supported. A prerelease is not uploaded until it
   becomes stable, and its tag must already match the stable package version.
4. Check the Actions run. The two PyPI jobs use the tested artifacts and OIDC,
   first for `bfee2`, then for `bfee3`. If an upload fails, use **Re-run failed
   jobs** within 30 days to reuse those artifacts. Existing files must have matching SHA256
   hashes. Do not rebuild or move the tag to replace published files.

## Conda publication

The [conda-forge updater](https://conda-forge.org/docs/maintainer/updating_pkgs/)
monitors the PyPI `bfee2` source distribution, not the PyPI alias. It updates the
version, checksum and build number in one [feedstock PR](https://github.com/conda-forge/bfee2-feedstock/pulls).
Eligible bot version PRs merge automatically after checks pass. The feedstock's
[GitHub Actions](https://github.com/conda-forge/bfee2-feedstock/actions) then
publish `bfee2` and its exactly pinned `bfee3` alias. This can take hours and
can proceed even if the PyPI alias upload needs a retry. The PyPI run does not
certify that either conda package is live.

The bot polls the latest PyPI version, not every release. Wait for both conda
outputs before publishing the next version. For a missed version or a backport
that is not the latest on PyPI, open a feedstock PR from a fork with that
version, its PyPI sdist SHA256 and build number 0. Use a maintenance branch
for older releases rather than downgrading the default branch.

If no PR appears, check [bot status](https://conda-forge.org/status/#version_updates)
and open version PRs. Resolve CI failures in the feedstock. Changes made by a
maintainer to the bot PR may require manual review and merge. Check both
`conda search --override-channels -c conda-forge bfee2` and the same command
for `bfee3` before announcing conda availability.
