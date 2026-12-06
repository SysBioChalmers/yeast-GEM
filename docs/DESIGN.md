# yeast-GEM documentation: design and content guide

This document is the source of intent. It describes how the site should be designed and what it should contain, not the current state of `main`. When the site and this document disagree, the site is brought in line, or the decision is recorded here first.

The site follows the `docs-site` standard of [CompMetEng/skills](https://github.com/CompMetEng/skills). Differences from the standard are listed in section 6.

## 1. Purpose

An introduction to the yeast-GEM model and to the MATLAB and Python tools of this repository, for people who use the model and for people who curate it. The site lives in `docs/` of the model repository and is published on Read the Docs.

## 2. Principles

- **Both languages together.** MATLAB and Python appear side by side in linked tabs.
- **One place per fact.** The README, `CONTRIBUTING.md`, `model/README.md` and `data/testResults/README.md` stay the detailed references; the site summarises and links.
- **Executed examples.** Python blocks on guide pages are run in CI and compared with the output shown.
- **Low maintenance.** The site holds no numbers that change with each curation, except in executed examples. The release notes include `history.md`.
- **Curated content.** A small set of correct pages is preferred to a large set of stale ones.

## 3. Technical foundation

- Sphinx, MyST Markdown, PyData theme, `sphinx-design`, `sphinx-copybutton`. Read the Docs builds with warnings as errors (`.readthedocs.yaml` at the repository root).
- Scripts in `docs/scripts/` are copies of the `docs-site` scripts with the paths adapted to this layout; `project.yml` holds the settings.
- The documented version is read from the newest heading of `history.md`.

## 4. Site structure

Home; Installation (MATLAB, Python); The model (content, files, environments, validation, releases); Guide (getting started, simulating growth, curating); Citations.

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

## 7. Open questions

- Execute the MATLAB blocks in CI with `matlab-actions` and a RAVEN 3 checkout, after the functions settle.
- Ecosystem page (ecYeastGEM and other derived models).
- Function reference pages (biomass, gene essentiality, model tests).
- Whether the README should point to this site.
- Formalise the contributing guidelines, in particular how curation of the YAML source works (`model/yeast-GEM.yml`, the annotation TSV files, `loadYeastYaml` and `saveYeastYaml`, the curation scripts and the pull request checks). The page [Curating the model](guide/curating.md) summarises the current `CONTRIBUTING.md` and is revised when the guidelines are settled.

## 8. Decisions log

- 2026-12-05: site created in `docs/` of the repository, hosted on the existing Read the Docs project `yeast-gem`.
- 2026-12-05: no upgrade page; ecosystem page deferred.
