# Releases and versions

<!-- docs-site: concept-page -->

A release has a version number of the form `X.Y.Z`, and a heading with that number in `history.md`. Each pull request adds a line under the heading `Unreleased`, which a release renames to its version. The release workflow of the repository stamps the version, runs the tests, exports the model files, and opens a pull request into `main` that a maintainer approves. The merged release is tagged, published on GitHub and archived on [Zenodo](https://zenodo.org/records/1494182).

## Publications

Cite the publication of the major version that was used. The most recent is first.

| Versions | Publication |
| --- | --- |
| Yeast9 (9.x) | Zhang C et al. (2024). **Yeast9: a consensus genome-scale metabolic model for *S. cerevisiae* curated by the community.** Molecular Systems Biology. <https://doi.org/10.1038/s44320-024-00060-7> |
| Yeast8 (8.x) | Lu H et al. (2019). **A consensus *S. cerevisiae* metabolic model Yeast8 and its ecosystem for comprehensively probing cellular metabolism.** Nature Communications 10: 3586. <https://doi.org/10.1038/s41467-019-11581-3> |
| First consensus network | Herrgård MJ et al. (2008). **A consensus yeast metabolic network reconstruction obtained from a community approach to systems biology.** Nature Biotechnology 26: 1155-1160. <https://doi.org/10.1038/nbt1492> |

## Citing a version

Cite the publication and the version that was used, for example: "The yeast consensus genome-scale model (Zhang et al. 2024), version X.Y.Z, was used." Every release is archived on [Zenodo](https://zenodo.org/records/1494182), and the record of a release gives the citation details of that version.

## Coming from an earlier version

A reaction or metabolite keeps its identifier between releases, and a retired identifier is not used again. The following changes affect scripts and results from an earlier release:

- **Removed reactions and metabolites:** {repo}`deprecatedReactions.tsv <data/deprecatedIdentifiers/deprecatedReactions.tsv>` and {repo}`deprecatedMetabolites.tsv <data/deprecatedIdentifiers/deprecatedMetabolites.tsv>` list those removed since release 8.0.0, with the last release that holds them, the reason and, where there is one, the replacement. Most were removed in 8.1.0 (lumped lipid species) and in 9.1.0 (generic reactions and protein modifications). Removed genes are not listed.
- **Lipids:** release 8.1.0 replaced the lumped lipid species by lipid backbones and chains. Lipid metabolites such as `s_1346` (phosphatidylcholine) are the backbone since then, with another formula.
- **Metabolite identifiers in the SBML file:** they include the compartment up to release 8.5.0, for example `s_0001[ce]`. From release 8.6.0, RAVEN and cobrapy read them as `s_0001`.
- **Default bounds:** release 9.1.0 blocks the carnitine shuttle, glutamate synthase and glycine cleavage, and release 9.1.2 blocks the proton leaks, see [Reactions that are blocked by default](content.md#reactions-that-are-blocked-by-default). Release 9.1.0 also limited 89 proton symport and antiport reactions to import, and release 9.1.2 restored their bounds.

The [release notes](#release-notes) list all changes.

## Branches

| Branch | Content |
| --- | --- |
| `main` | The reviewed model of the latest release, with the exported formats |
| `develop` | The integration branch that all pull requests target; the YAML source without exported formats |

## Release notes

The list below is the file `history.md` of the repository. On `develop`, its section Unreleased lists the changes since the latest release.

```{include} ../../history.md
:start-line: 1
```
