# Contributing to yeast-GEM

Thank you for considering a contribution to yeast-GEM, the consensus genome-scale metabolic model of *Saccharomyces cerevisiae*. Corrections, new reactions, annotations, code, documentation and bug reports are all welcome. Everyone who contributes a commit or a review to a release is listed as an author of its [Zenodo record](https://zenodo.org/records/1494182).

Please follow our [code of conduct](CODE_OF_CONDUCT.md) in issues, pull requests and discussions.

- [Ways to contribute](#ways-to-contribute)
- [Reporting an issue](#reporting-an-issue)
- [Setting up](#setting-up)
- [Changing the model](#changing-the-model)
- [Changing code or documentation](#changing-code-or-documentation)
- [The life of a pull request](#the-life-of-a-pull-request)
- [Branches and commit messages](#branches-and-commit-messages)

Members of the development team also follow [MAINTAINING.md](MAINTAINING.md), which covers reviews, merges and releases.

## Ways to contribute

- **Report a problem** in the model, such as a wrong annotation or an unexpected simulation result, or in the code or documentation: open an [issue](#reporting-an-issue).
- **Curate the model**: correct or add reactions, metabolites, genes and annotations, in a pull request. See [Changing the model](#changing-the-model).
- **Improve the code or the documentation**: the MATLAB functions in `code`, the Python package `yeastgem` in `code/python`, and the documentation site in `docs`. See [Changing code or documentation](#changing-code-or-documentation).
- **Review pull requests** and answer questions in the [discussion forum](https://github.com/SysBioChalmers/yeast-GEM/discussions).

To find something to work on, look at the issues labelled [help wanted](https://github.com/SysBioChalmers/yeast-GEM/labels/help%20wanted). Before you start, comment on the issue, or open one for your idea, and assign it to yourself. This avoids duplicated work, and others may point you to earlier work.

Ask a question in the [discussion forum](https://github.com/SysBioChalmers/yeast-GEM/discussions), or in the issue that you are working on.

## Reporting an issue

Check that a similar [issue](https://github.com/SysBioChalmers/yeast-GEM/issues) does not exist, and comment there if it does. In a new issue:

- state the release or branch that you used, and the software that you used to load the model;
- give the code and the files that reproduce the problem;
- for an error in the model, give the identifiers of the reactions, metabolites or genes, and the evidence: a reference, a database entry or data.

## Setting up

1. Install the software listed for developers in the [README](../README.md#developer): RAVEN 3 for MATLAB, or the `yeastgem` package for Python.
2. Fork the repository on GitHub and clone your fork:
   ```
   git clone https://github.com/<your GitHub name>/yeast-GEM.git
   ```
3. For Python, install the package with its development tools:
   ```
   pip install -e "yeast-GEM/code/python/[dev]"
   ```
4. Create a branch from `develop`, named as described in [Branches](#branches):
   ```
   cd yeast-GEM
   git checkout develop
   git checkout -b fix/descriptive-name
   ```

## Changing the model

### Load, edit and save

The model is the file `model/yeast-GEM.yml` together with the annotation tables `model/reactions.tsv`, `model/metabolites.tsv` and `model/genes.tsv`; [model/README.md](../model/README.md) describes the files. Change the model by loading it, editing it and saving it, in MATLAB or in Python:

```matlab
model = loadYeastYaml();
% edit the model
saveYeastYaml(model);
```

```python
from yeastgem import load_yeast_yaml, save_yeast_yaml

model = load_yeast_yaml()
# edit the model
save_yeast_yaml(model)
```

Loading merges the annotation tables into the model. Saving applies the canonical medium, adds SBO terms, checks aerobic and anaerobic growth, and writes `model/yeast-GEM.yml`. Do not edit `model/yeast-GEM.yml` by hand.

`saveYeastYaml(model,true,false,{'xml','txt'})` (its `formats` input) and `commit_yeast_model` write `.xml`, `.txt`, `.xlsx` and `.mat` files for testing with other software. Do not commit these files: a release creates them on `main`.

### Identifiers and annotations

- **New reaction, metabolite or gene:** add a row for it to `reactions.tsv`, `metabolites.tsv` or `genes.tsv`.
- **Removed reaction or metabolite:** add its identifier to `data/deprecatedIdentifiers/deprecatedReactions.tsv` or `deprecatedMetabolites.tsv`. A deprecated identifier is never used again.
- **Renamed reaction or metabolite:** change the `name` column of its row in the table to match.
- **Cross-references** (KEGG, BiGG, ChEBI, MetaNetX, EC numbers, UniProt) are in the tables, not in `model/yeast-GEM.yml`. Edit the column of the table directly; no toolbox is needed. The scripts in [code/python/annotation](../code/python/annotation/README.md) check the identifiers against MetaNetX.

### Record the change

The pull request is the record of the change: its description says what changed and why, and its diff of `model/yeast-GEM.yml` and the tables shows the change itself. Two additions are needed in some cases.

**A curation script**, when the change is computed rather than typed: derived from a data file or a database, or one rule applied to many reactions, metabolites or genes. The script lets a reviewer and later curators repeat the change.

- Write it in MATLAB or Python, starting from [TEMPLATEcuration.m](../code/modelCuration/TEMPLATEcuration.m) or [TEMPLATEcuration.py](../code/modelCuration/TEMPLATEcuration.py).
- Name it after the issue that it resolves, or the pull request if there is no issue, for example `code/modelCuration/issue434_proton_symport_bounds.m`.
- Keep the data that only this script reads in a folder of the same name in `data/modelCuration`. Data that can be reused belong in `data/physiology` or `data/databases`.
- The script loads the model with `loadYeastYaml` or `load_yeast_yaml`, and ends with `saveYeastYaml` or `save_yeast_yaml`. Run on `model/yeast-GEM.yml` of the target branch, it gives the `model/yeast-GEM.yml` of the pull request.

**A line in `history.md`**, under the heading `### Unreleased:` at the top, in the group that fits: Features, Fixes or Chore. Add the heading if the last release removed it. The line states the change for a user of the model and ends with the pull request number, which you add once the pull request is open:

```markdown
### Unreleased:
- Fixes:
  - HMP-P synthase uses histidine and pyridoxal 5'-phosphate; thiamine uptake is open in the anaerobic environment. (PR #423)
```

A change that users of the model or the code do not notice, such as a change to CI, needs no line.

### Conventions

- Names of reactions and metabolites use no unconventional characters, such as Greek letters.
- New genes use their systematic names in the [*Saccharomyces* Genome Database](https://www.yeastgenome.org) as identifiers, such as `YFL058W`.
- Generic code goes in the matching folder of `code`, and data as TSV files in the matching folder of `data`.
- Binary files, such as `.mat` and `.xlsx`, are not committed.

## Changing code or documentation

- **MATLAB** functions are in `code`, and need RAVEN 3 on the MATLAB path.
- **Python** code is the package `yeastgem` in `code/python`; [code/python/README.md](../code/python/README.md) maps its functions. Before you push, run the linter and the tests as CI does:
  ```
  ruff check code/python
  cd code/python
  pytest
  ```
- **Documentation** is in `docs`, built with Sphinx; [docs/DESIGN.md](../docs/DESIGN.md) describes its structure and style. Build it as CI does:
  ```
  pip install -r docs/requirements.txt
  sphinx-build -W --keep-going -b html docs docs/_build/html
  ```

A change that users of the code notice, such as a new function or a changed result, gets a line in `history.md` as described in [Record the change](#record-the-change).

## The life of a pull request

1. **Open.** Push your branch and open a pull request from it into `develop` of `SysBioChalmers/yeast-GEM`. Tick "Allow edits from maintainers", so that reviewers can push small corrections. Open it as a draft to get early feedback; the checks run on drafts too. Its description:
   - names the issue that it resolves, as `Closes #123`. The issue then gets the label `wip`, and `fixed in develop` once the pull request is merged; it is closed at the next release. Write `Part of #123` for a pull request that resolves only part of an issue;
   - lists what changed. For reactions, a table with the identifier, name, previous and new equation or bounds, and gene rule, as in [#423](https://github.com/SysBioChalmers/yeast-GEM/pull/423);
   - gives the evidence for each change: a reference, a data file or an argument;
   - states the changes to earlier simulation results that a user would notice.

   Split a large contribution into pull requests that can be reviewed one by one.
2. **Checks.** GitHub Actions checks the pull request; [data/testResults/README.md](../data/testResults/README.md) describes each check. The workflow `model-qc.yml` measures the model of the pull request and of `develop` in the same run, and posts one comment with the difference. A pull request fails when:
   - the model cannot grow;
   - the identifiers or names of reactions and metabolites differ between `model/yeast-GEM.yml` and the tables;
   - a deprecated identifier is in use;
   - `model/yeast-GEM.yml` has a duplicated key or a reaction without metabolites;
   - `model/yeast-GEM.yml` fails the YAML lint, or does not survive a round trip through YAML or SBML;
   - a binary model file or `version.txt` is added (`branch-hygiene.yml`);
   - the tests of the Python package fail (`python.yml`).

   Other findings, such as a lower gene essentiality accuracy, are reported for the reviewers to weigh. `model-qc.yml` commits its results to `data/testResults` of your branch, in a commit named `chore: update model QC results [skip ci]`: pull before you push again. For a pull request from a fork, the workflow cannot write to the branch or comment; the checks still run, and the log of the run shows their result.
3. **Review.** A member of the development team reviews the pull request, and may ask for changes or push small corrections. Answer each comment in the pull request, and push the changes to the same branch.
4. **Merge.** Once it is approved, the checks pass and it has been open for at least a day, a maintainer merges it into `develop` with "Squash and merge". Its commits become one commit, titled with the title of the pull request.
5. **Release.** The change reaches `main` and the users of the model with the next release. Its line in `history.md` becomes part of the release notes, and the issue that it resolves is closed with a link to the release.

## Branches and commit messages

### Branches

- `develop`: the target of every pull request.
- `main`: the latest release. Only the release workflow changes it.
- `gh-pages`: the [landing page](https://sysbiochalmers.github.io/yeast-GEM/) and the MEMOTE reports. Only the administrator and workflows change it.
- `release/X.Y.Z` and `sync/main-to-develop-X.Y.Z`: created by the release workflow. Never create or push to one by hand.
- Any other branch starts with the type of change, as in commit messages, followed by a short description: `fix/proton-symport-bounds`, `feat/methanol-pathway`.

Never merge `main` into your branch or into `develop`: the binary model files are on `main` only, and `branch-hygiene.yml` fails every pull request that brings them to `develop`. Update your branch from `develop` instead.

### Commit messages

Commit messages, and the titles of pull requests, have the form `type: description`, with the description in the imperative and without a full stop:

| Type | Use |
| --- | --- |
| `feat` | a new reaction, metabolite, gene, function or dataset |
| `fix` | a correction of the model or the code |
| `refactor` | a change of the code that keeps its behaviour |
| `style` | formatting only |
| `docs` | documentation and comments |
| `test` | tests |
| `ci` | GitHub Actions workflows |
| `chore` | maintenance, such as dependencies and generated files |

For example `fix: restore the directions of 89 proton symport reactions` or `feat: methanol assimilation pathway`. Explain the reason for a change in the body of the commit message. The title of the pull request matters most: it becomes the commit on `develop`.

## Acknowledgments

These guidelines are based on those of [opencobra/cobrapy](https://github.com/opencobra/cobrapy/blob/devel/.github/CONTRIBUTING.rst) and [SysBioChalmers/RAVEN](https://github.com/SysBioChalmers/RAVEN/wiki/DevGuidelines), and organised following the [CNCF contributing guide template](https://contribute.cncf.io/projects/best-practices/templates/contributing).
