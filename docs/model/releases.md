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

Cite the publication and the version that was used, for example: "The yeast consensus genome-scale model (Zhang et al. 2024), version 9.1.1, was used." Every release is archived on [Zenodo](https://zenodo.org/records/1494182), and the record of a release gives the citation details of that version.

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
