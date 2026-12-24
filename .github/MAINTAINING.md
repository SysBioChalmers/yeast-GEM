# Maintaining yeast-GEM

This guide is for the development team and the administrator of yeast-GEM. It adds to [CONTRIBUTING.md](CONTRIBUTING.md), which every contributor follows.

- [Roles](#roles)
- [Reviewing pull requests](#reviewing-pull-requests)
- [Merging pull requests](#merging-pull-requests)
- [Managing dependencies](#managing-dependencies)
- [Releasing a new version](#releasing-a-new-version)

## Roles

**Members of the development team** have write access. They create branches in `SysBioChalmers/yeast-GEM` instead of a fork, and review the pull requests of others. `main` and `develop` are protected: every change goes through a pull request with an approving review, and nobody reviews their own pull request. When you open a pull request, request a review from members who know the subject, and add [labels](https://github.com/SysBioChalmers/yeast-GEM/labels).

**The administrator**:

- keeps the conventions and standards of the model;
- keeps the repository organised, without duplicated functions or data, and with consistent file names;
- updates the dependencies;
- assigns reviewers and labels to pull requests from outside the team;
- keeps issues labelled, and closes them once the fix is released;
- decides when contributors disagree;
- merges pull requests and makes releases.

## Reviewing pull requests

Check:

- **Checks:** every check passes. Branch protection does not enforce this, so check it before you approve. Look at the comment of `model-qc.yml` for regressions, such as a lower growth R² or gene essentiality accuracy, and ask for an explanation of each.
- **Evidence:** every change has a reference, a data file or an argument in the description.
- **Records:** the description lists the changes; `history.md` has a line for a change that users notice; a computed change has a curation script.
- **Reproducibility:** for a curation script, copy `model/yeast-GEM.yml` of the target branch into your checkout of the pull request, run the script, and confirm that `git diff` shows no difference from the pull request.
- **Model identity:** the `id`, `name` and `version` fields of the `metaData` block in `model/yeast-GEM.yml` are unchanged. A release sets them.
- **Conventions:** names and identifiers follow the conventions of the model; when unsure, compare with similar reactions or metabolites. Scripts and data files are easy to follow.
- **Title:** the title of the pull request has the form `type: description`, since it becomes the commit on `develop`. Edit it if needed.

Write explicit comments, such as "Please include X here" instead of "X could be included here", and keep the discussion in the pull request.

## Merging pull requests

The merge method depends on the pull request:

| Pull request | Method | Why |
| --- | --- | --- |
| A contribution into `develop` | **Squash and merge** | One commit per change on `develop`, titled `type: description (#N)` |
| `release/X.Y.Z` into `main` | **Create a merge commit** | `main` must contain the commits of `develop` |
| `sync/main-to-develop-X.Y.Z` into `develop` | **Create a merge commit** | `develop` must contain the release commit of `main` |

Never squash or rebase the two release pull requests. A squash copies the content without the history: git then no longer knows that the branches share their commits, and the next release pull request conflicts in every file that changed on both. The workflow says so in the description of both pull requests.

Merge a contribution when it has an approving review from a member with write access, every check passes, and it has been open for at least a day, so that other members can comment.

## Managing dependencies

- The `yeastgem` package declares its dependencies in `code/python/pyproject.toml`.
- The older Python code in `code` and the MEMOTE workflows install `code/requirements/requirements.txt`, compiled from `requirements.in` with [pip-tools](https://github.com/jazzband/pip-tools): edit `requirements.in`, then run `pip-compile requirements.in` in `code/requirements`.
- The documentation site installs `docs/requirements.txt`.
- The release writes the model files with `raven-toolbox`, in the version that `code/python/pyproject.toml` requires. The MATLAB code needs RAVEN 3; [Getting started](../docs/guide/getting-started.md#set-up-the-functions) and the [README](../README.md#installation--usage) name its version.

Update dependencies on a separate branch, and check the results of `model-qc.yml` before merging.

## Releasing a new version

Make a release when `develop` has substantial new work, as a rule of thumb after about three merged pull requests. yeast-GEM follows [semantic versioning](https://semver.org), adapted to models:

- **Major** releases are rare, and accompany a publication. Backward compatibility is kept where possible.
- **Minor** releases change the model substantially: genes, reactions and metabolites from a new genome annotation, several new annotation fields, a new formalism, or several new pathways.
- **Patch** releases change little: a single new annotation field, corrected formulas or charges, new toolbox versions, reorganised data or refactored code.

The workflow [`release.yml`](workflows/release.yml) makes the release; the administrator starts it and reviews what it produces. The release notes come from `history.md`.

1. Read the `### Unreleased:` section of `history.md` on `develop`. If it misses a change or describes one unclearly, correct it in a pull request into `develop`. Also start the workflow [`examples.yml`](workflows/examples.yml) on `develop`. If it fails because a change of the model altered a printed number, refresh the pages in the same pull request: install the package with `pip install -e code/python pyyaml`, run `python docs/scripts/build_example_data.py` and `python docs/scripts/run_examples.py --language python --update`, and correct the same numbers in the MATLAB tabs by hand.
2. Start the [release workflow](https://github.com/SysBioChalmers/yeast-GEM/actions/workflows/release.yml) with "Run workflow". Choose **Use workflow from: develop**, so that the workflow of the code being released runs, and give the new version `X.Y.Z`. To release an earlier state of `develop`, give its commit under "Commit of develop to release"; the commit has to be on `develop`, and later commits stay out of the release (add their `history.md` lines to `### Unreleased:` on `develop` afterwards). The workflow:
   - checks that `X.Y.Z` is one step up from the current version and that `history.md` has entries for it, and creates `release/X.Y.Z` from `develop`, or from the given commit;
   - renames the heading `### Unreleased:` to `### yeast X.Y.Z:`, sets the version and date in `model/yeast-GEM.yml`, runs the model tests, and updates `README.md` and `data/testResults`;
   - writes `model/yeast-GEM.xml`, `.txt`, `.xlsx` and `.mat` with `raven-toolbox`, after checking that the model grows aerobically and anaerobically;
   - takes a MEMOTE snapshot, and opens a pull request from `release/X.Y.Z` into `main`, with the release notes in its description.
3. Review that pull request: the comment of `model-qc.yml`, the MEMOTE snapshot and the release notes. After at least a day and an approving review, merge it with **Create a merge commit**.
4. The push to `main` starts the workflow again. It tags `vX.Y.Z`, publishes the GitHub release with the `history.md` entries as its notes, and closes the issues labelled `fixed in develop` whose fix is in the release. It then opens a pull request from `sync/main-to-develop-X.Y.Z` into `develop`, without the release-only files and with the `README.md` and `model/yeast-GEM.yml` of `develop`. Merge it with **Create a merge commit**. If pull requests were merged into `develop` after step 2, move their `history.md` lines to a new `### Unreleased:` heading in that pull request.

   If the release does not appear, start the workflow again with **Use workflow from: main** and the version under "Version already merged into main". The workflow does nothing once the release exists, so if the release appeared but a later step failed, finish that step by hand. If the merge of `main` into `develop` conflicts outside `README.md` and `model/yeast-GEM.yml`, the workflow stops before the sync-back pull request: merge `main` into a branch from `develop` by hand, and open that pull request yourself.
5. Correct the [Zenodo](https://zenodo.org/records/1494182) record that the GitHub release creates:
   - the title is `SysBioChalmers/yeast-GEM: yeast X.Y.Z`;
   - the version is `vX.Y.Z`;
   - the authors include every commit author and reviewer of the release;
   - the language is English;
   - grant identifiers are added where they apply.

   Save and publish the edits. The record can take some minutes to appear.
