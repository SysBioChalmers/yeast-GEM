# yeast-GEM documentation: design and content guide

This document is the source of intent. It describes how the site should be designed and what it should contain, not the current state of `main`. When the site and this document disagree, the site is brought in line, or the decision is recorded here first.

The site follows the `docs-site` standard of [CompMetEng/skills](https://github.com/CompMetEng/skills). Differences from the standard are listed in section 6.

## 1. Purpose

An introduction to the yeast-GEM model and to the MATLAB and Python tools of this repository, for people who use the model and for people who curate it. The site lives in `docs/` of the model repository and is published on Read the Docs.

## 2. Principles

- **Both languages together.** MATLAB and Python appear side by side in linked tabs.
- **One place per fact.** The README, `CONTRIBUTING.md`, `MAINTAINING.md`, `model/README.md` and `data/testResults/README.md` stay the detailed references; the site summarises and links.
- **Executed examples.** Python blocks on the home page, the guide pages and the pages of The model are run in CI and compared with the output shown.
- **Low maintenance.** The site holds no numbers that change with each curation, except in executed examples. The release notes include `history.md`.
- **Curated content.** A small set of correct pages is preferred to a large set of stale ones.

## 3. Technical foundation

- Sphinx, MyST Markdown, PyData theme, `sphinx-design`, `sphinx-copybutton`. Read the Docs builds with warnings as errors (`.readthedocs.yaml` at the repository root).
- Scripts in `docs/scripts/` are copies of the `docs-site` scripts with the paths adapted to this layout; `project.yml` holds the settings.
- The documented version is read from the newest release heading of `history.md`; the heading `Unreleased` above it is skipped. The header shows this version for builds of `main` and of release tags, and `develop` for all other builds.

## 4. Site structure

Home; The model (overview with environments and validation, content, files, releases); Getting started; Simulating conditions; Functions; Curating the model; Ecosystem. The site stays lean: a page is added only when its content does not fit an existing one. The citations are on the home page and, with the earlier publications, on the releases page.

## 5. Conventions

- Code tabs are labelled MATLAB and Python, linked, with MATLAB first.
- Prose follows `craft:writing`.
- Pull requests that touch only `docs/` change no model file.

## 6. Differences from the standard

| Difference | Reason |
| --- | --- |
| The site is a folder of the model repository, with no submodules and no `update-submodules.yml` | The documented source is this repository |
| `DESIGN.md`, `requirements.txt` and the scripts are under `docs/` | The repository root belongs to the model |
| No generated API reference, no name-pairing page, no `autolink.py`, no `gen_api_pages.py` | The MATLAB help of `code/` is not in the NumPy style, and the functions are changing |
| `check_site.py`, `project.py`, `run_examples.py` and `check_names.py` differ from the plugin copies in their root paths and required files | In-repo layout |
| The logo is a mascot without wordmark; the home page and navbar add the name as text, and a dark-mode variant has a light border | The logo file has no text |
| Only Python examples are executed | The MATLAB functions are being revised; the MATLAB blocks are marked as not run |
| No installation page (set-up is a section of Getting started), no `guide/index.md`, and no `references.md` (the citations are on the home page and the releases page) | The site is kept lean; the pages would each hold under 40 lines |
| The environments and validation sections are in `model/index.md` | Each was a page of under 20 lines |
| Getting started has no Functions section, and `check_site.py` does not require one | The functions are named in the examples that use them |
| Only the pages of "The model" have a left sidebar (`html_sidebars` in `conf.py`) | The other pages have no pages below them, so their section navigation is empty; the headings are in the right sidebar |

## 7. Open questions

- Execute the MATLAB blocks in CI with `matlab-actions` and a RAVEN 3 checkout, after the functions settle.
- Function reference pages (biomass, gene essentiality, model tests).

## 8. Decisions log

- 2026-12-05: site created in `docs/` of the repository, hosted on the existing Read the Docs project `yeast-gem`.
- 2026-12-05: no upgrade page; ecosystem page deferred.
- 2026-12-11: contributing guidelines settled, and [Curating the model](guide/curating.md) revised to match them. `CONTRIBUTING.md` and `MAINTAINING.md` hold the details.
- 2026-12-11: the release workflow (PR #441) writes the model files in Python with raven-toolbox. The release notes stay in `history.md`.
- 2026-12-11: the README links to the site with a badge and a sentence in the description.
- 2026-12-11: ecosystem page added, with ecYeastGEM (distributed from CompMetEng/ecModels) and the software around the model.
- 2026-12-11: pages merged to keep the site lean: one Installation page, environments and validation in the model overview, and one Getting started page that includes the simulation. The citations page is removed.
- 2026-12-12: links to files of the repository use the roles `repo` and `repodir` (`extlinks` in `conf.py`). They point to the branch or tag that Read the Docs builds, and to `develop` for pull request and local builds, so a release of the site links to the files of that release.
- 2026-12-12: the Validation section shows the figures that the validation code writes to `data/testResults` (`yeastgem.model_tests.report`). `conf.py` copies them into `_static/validation/` at build time, so the site never holds its own copy.
- 2026-12-12: the Installation page is removed. The model files need no installation; set-up is only needed for the functions, which need RAVEN or raven-toolbox, so it is a section of Getting started that links to their documentation for the solver.
- 2026-12-12: the footer of every page links to the lab and to the documentation of RAVEN and GECKO (`_templates/site-footer.html`), as the sibling sites do.
- 2026-12-12: page views are counted with GoatCounter (`yeast-gem.goatcounter.com`), which sets no cookies.
- 2026-12-12: a Functions page (`guide/functions.md`) lists the MATLAB and Python function pairs and the deprecated functions, written by hand because the function names come from RAVEN and `yeastgem`; `check_names.py` verifies the `yeastgem` and yeast-GEM names, and the RAVEN names are in `known_names.txt`.
- 2026-12-24: the home page lists entry points under "Where to start" in place of three cards, as raven-docs and gecko-docs do. The menu, the language tabs and the page structure stay as they are.
- 2026-12-24: Getting started begins with the SBML file, which needs no set-up. The quick start of the home page uses it as well. `develop` holds no SBML file, so the examples workflow builds it (`scripts/build_example_data.py`).
- 2026-12-24: the environments table states the purpose and the effect of an environment and links to its file for the reactions.
- 2026-12-24: a section "Coming from an earlier version" on the releases page revises the decision of 2026-12-05 against an upgrade page: it is a section, and the details are in `data/deprecatedIdentifiers`.
- 2026-12-24: a section "What the model does not cover" follows Validation, and Simulating conditions shows a simulation with measured uptake rates.
- 2026-12-24: the page Simulating conditions (`guide/simulating.md`) holds the exchange reactions, the change of carbon source, the measured rates and the laboratory strain, because Getting started would have eleven sections with them.
- 2026-12-24: Curating the model has one executed example, a past change whose effect a simulation shows. Model content explains the confidence scores.
- 2026-12-24: running text is limited to 46 rem; tables and code keep the width of the column.
