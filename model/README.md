# yeast-GEM model and annotation files

This directory contains the yeast-GEM model and annotation files.

## Model

The model is available as `.xml`, `.txt`, `.yml`, and (on `main` only) `.xlsx` and `.mat`.

`model/yeast-GEM.yml` is the file to edit directly when curating the model
(yeast-GEM#379) — reactions, metabolites, genes, stoichiometry, bounds,
gene-reaction rules, subsystems, SBO terms and confidence scores all live
there. It is intentionally **not** the place to look for cross-reference
identifiers to external databases (KEGG, BiGG, ChEBI, MetaNetX, EC numbers,
UniProt), or for ΔG values: those live in the TSV files described below
instead, kept separate so the yml stays lean, diffable, and reviewable
directly on GitHub.

`loadYeastYaml.m`/`load_yeast_yaml` (Python: `code/python/yeastgem`) merges
the TSV annotation back in automatically after reading the yml (via
`annotateGEM.m`/`annotate_gem`), so day-to-day curation sees exactly the
same fully-annotated model as before this split — the merge is
transparent. `saveYeastYaml.m`/`save_yeast_yaml` applies the canonical
medium, SBO terms and aerobic/anaerobic growth checks, then writes
`model/yeast-GEM.yml` from a stripped copy (so it stays lean) — this is
the function every curation script should call after editing a model.
For a local `.xml`/`.txt`/`.xlsx`/`.mat` build (MATLAB) or `.xml`/`.txt`
(Python) from the full, unstripped model, use
the `formats` input of `saveYeastYaml` (MATLAB) or `save_yeast_yaml` (Python) — most curation
never needs it, since routine PRs only change `model/yeast-GEM.yml` and
the annotation tsvs.

## Reaction, Metabolite, and Gene Annotation

External identifiers for yeast-GEM reactions, metabolites, and genes are
provided as `tsv` files, one row per entity, keyed by `id`. A multi-valued
column (e.g. a reaction with more than one EC number) is `;`-joined within
the cell.

`reactions.tsv` and `metabolites.tsv` also carry a `name` column, right
after `id`, so the file is readable without cross-referencing the yml.
**`model/yeast-GEM.yml` is authoritative for names** — renaming a reaction
or metabolite is a model edit, the same category as changing its formula or
bounds, so it's still done in the yml, never in the tsv directly. The tsv's
`name` column is a read-only copy, kept in sync by convention; CI fails the
build if the two disagree (`model_qc.py`'s `name_mismatches` check, a gate —
see [data/testResults/README.md](../data/testResults/README.md)), so drift
gets caught rather than silently accumulating. If you rename something in
the yml, update the matching tsv row's `name` column in the same change.

* `reactions.tsv`:

| column            | content                                    |
|-------------------|---------------------------------------------|
| `id`              | identical to the reaction's `id` in the yml |
| `name`            | identical to the reaction's `name` in the yml (read-only copy — see above) |
| `bigg.reaction`   | BiGG reaction ID                            |
| `ec-code`         | EC number(s)                                |
| `kegg.pathway`    | KEGG pathway ID(s)                          |
| `kegg.reaction`   | KEGG reaction ID                            |
| `metanetx.reaction` | MetaNetX reaction ID                      |

* `metabolites.tsv`:

| column              | content                                       |
|---------------------|------------------------------------------------|
| `id`                | identical to the metabolite's `id` in the yml  |
| `name`              | identical to the metabolite's `name` in the yml (read-only copy — see above) |
| `bigg.metabolite`   | BiGG metabolite ID                             |
| `chebi`             | ChEBI ID                                       |
| `kegg.compound`     | KEGG compound ID                               |
| `metanetx.chemical` | MetaNetX chemical ID                           |
| `smiles`            | SMILES structure                               |

* `genes.tsv`:

| column    | content     |
|-----------|-------------|
| `id`      | identical to the gene's `id` in the yml |
| `uniprot` | UniProt ID  |

To curate a cross-reference identifier, edit the matching column directly —
no RAVEN, cobrapy, or other package required, the same way the yml itself is
meant to be hand-edited (yeast-GEM#379). A newly added reaction, metabolite,
or gene needs a (possibly mostly-blank) row added to the matching TSV too;
CI's `model_qc.py` gates the build on the model and the tsvs agreeing exactly
(id-for-id, and name-for-name — see [data/testResults/README.md](../data/testResults/README.md)).

Removing a reaction or metabolite needs its row deleted here *and* an entry
added to `data/deprecatedIdentifiers/deprecatedReactions.tsv` or
`deprecatedMetabolites.tsv`, so the retired id stays resolvable instead of
silently vanishing — CI reports (does not block) when this is missed.

## ΔG values

Estimated reaction/metabolite ΔG values live in
[`data/databases/model_rxnDeltaG.tsv`](../data/databases/model_rxnDeltaG.tsv)
and
[`data/databases/model_metDeltaG.tsv`](../data/databases/model_metDeltaG.tsv)
— never in `model/yeast-GEM.yml` or any exported `.xml`/`.txt`/`.xlsx`/`.mat`,
deliberately: these are group-contribution/eQuilibrator-style estimates, not
curator-verified values, so they should not be mistaken for the same kind of
ground truth as the rest of the model.

Loading and saving them is fully opt-in and decoupled from routine curation
— `loadYeastYaml`/`saveYeastYaml` (Python: `load_yeast_yaml`/`save_yeast_yaml`)
never touch them, and the `formats` input of `saveYeastYaml`/`save_yeast_yaml` strips them from
whatever it exports even if the model happens to carry them in memory. Call
`loadDeltaG` (RAVEN) and `load_delta_g` (raven-toolbox) to add them to a model, and
`saveDeltaG` and `save_delta_g` to persist any changes back to these files
(MATLAB: `loadDeltaG(model,'metFile',...,'rxnFile',...)`).
