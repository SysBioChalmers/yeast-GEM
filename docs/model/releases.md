# Releases and versions

<!-- docs-site: concept-page -->

A release has a version number of the form `X.Y.Z`, and a heading with that number in `history.md`. Each pull request adds a line under the heading `Unreleased`, which a release renames to its version. The release workflow of the repository stamps the version, runs the tests, exports the model files, and opens a pull request into `main` that a maintainer approves. The merged release is tagged, published on GitHub and archived on [Zenodo](https://zenodo.org/records/1494182).

## Citing a version

Cite the yeast9 publication and the version that was used, for example: "The yeast consensus genome-scale model (Zhang et al. 2024), version 9.1.1, was used." The Zenodo record of each release gives the citation details of that version. [Citations](../references.md) lists the publications.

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
