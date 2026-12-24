"""Sphinx configuration for the yeast-GEM documentation.

`.readthedocs.yaml` builds from this file; docs/requirements.txt lists the
Python dependencies of the build. The site follows the `docs-site` standard of
CompMetEng/skills; a difference from the template is listed in DESIGN.md.
"""

from __future__ import annotations

import os
import re
import shutil
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parent.parent


def documented_version() -> str:
    """The version of the newest release heading in history.md."""
    text = (REPOSITORY / "history.md").read_text(encoding="utf-8")
    match = re.search(r"^#+ yeast (\d+\.\d+\.\d+\S*?):?\s*$", text, re.M)
    return match.group(1) if match else ""


def repository_ref() -> str:
    """The branch, tag or commit of the repository that links to files point to.

    Read the Docs builds a tag or a branch from the revision it names. A pull
    request build points to the commit that it builds, so that links to files
    that the pull request adds resolve. Local builds point to `develop`, which
    holds the development version of the files.
    """
    ref = os.environ.get("READTHEDOCS_GIT_IDENTIFIER", "")
    if os.environ.get("READTHEDOCS_VERSION_TYPE") == "external":
        return os.environ.get("READTHEDOCS_GIT_COMMIT_HASH") or "develop"
    return ref or "develop"


def build_label() -> str:
    """The version for a build of `main` or of a release tag, and `develop` for every other build."""
    ref = repository_ref()
    if ref == "main" or re.fullmatch(r"v\d+\.\d+\.\d+\S*", ref):
        return documented_version()
    return "develop"


def copy_validation_figures() -> None:
    """Copy the figures of the validation results into the static folder.

    The figures are written by the validation checks into data/testResults, so
    the site shows those of the revision that it documents. The copies are not
    committed.
    """
    source = REPOSITORY / "data" / "testResults"
    target = Path(__file__).resolve().parent / "_static" / "validation"
    target.mkdir(parents=True, exist_ok=True)
    for name in (
        "growth.png",
        "essentialGenes.png",
        "anaerobic_flux_predictions.png",
        "anaerobic_products.png",
    ):
        if (source / name).is_file():
            shutil.copy2(source / name, target / name)


copy_validation_figures()

project = "yeast-GEM"
copyright = "SysBioChalmers"
author = "The yeast-GEM community"
release = version = documented_version()

extensions = [
    "myst_parser",
    "sphinx_design",
    "sphinx_copybutton",
    "sphinx.ext.extlinks",
]

# {repo}`text <path>` links to a file of the repository in the revision that
# the site documents.
extlinks = {
    "repo": (f"https://github.com/SysBioChalmers/yeast-GEM/blob/{repository_ref()}/%s", "%s"),
    "repodir": (f"https://github.com/SysBioChalmers/yeast-GEM/tree/{repository_ref()}/%s", "%s"),
}

source_suffix = {".md": "markdown"}
root_doc = "index"

myst_enable_extensions = [
    "colon_fence",  # the ::: directive spelling used throughout the site
    "deflist",
    "attrs_inline",
]
myst_heading_anchors = 4
# Straight quotes stay straight: the pages quote MATLAB and Python literals
# such as 'r_1714', which must paste back into code unchanged.
smartquotes = False

exclude_patterns = [
    "_build",
    "conf.py",
    "DESIGN.md",
    "scripts",
]

# External links that reject crawlers go here, each with the reason.
linkcheck_ignore: list[str] = [
    # These sites answer crawlers with 403.
    r"https://sourceforge\.net/",
    r"https://www\.sciencedirect\.com/",
    # A path in a link of history.md that GitHub rate-limits and that predates this site.
    r"https://github\.com/SysBioChalmers/yeast-GEM/blob/(main|master)/ComplementaryScripts",
    # Links of the repo and repodir roles to files of this repository. A pull request build
    # links to develop, which does not hold the files of the pull request yet, and GitHub
    # answers the many requests of one build with 429.
    r"https://github\.com/SysBioChalmers/yeast-GEM/(blob|tree)/develop/",
]
linkcheck_timeout = 20
linkcheck_retries = 2

html_theme = "pydata_sphinx_theme"
# pydata-sphinx-theme's own template appends "-- {{ project }}" to whatever
# html_title is, so the project name must not be repeated here.
html_title = "yeast-GEM documentation"
html_favicon = "_static/yeast-icon.png"
html_static_path = ["_static"]
# site-footer.html is the footer of every page.
templates_path = ["_templates"]
html_css_files = ["custom.css"]
# Remembers the language of the code tabs across pages, browser tabs and visits.
html_js_files = [
    "language-sync.js",
    # Page-view statistics of GoatCounter, which sets no cookies.
    (
        "https://gc.zgo.at/count.js",
        {"async": "async", "data-goatcounter": "https://yeast-gem.goatcounter.com/count"},
    ),
]
html_show_sourcelink = False

# Only "The model" has pages below it, so only its pages have a left sidebar.
# The other pages are reached from the top bar, and their headings are in the
# right sidebar.
html_sidebars = {
    "index": [],
    "ecosystem": [],
    "guide/*": [],
}

html_theme_options = {
    # All pages of the top level are in the header, without a "More" list.
    "header_links_before_dropdown": 6,
    "show_nav_level": 1,
    "navigation_depth": 4,
    # Only the active path expands.
    "collapse_navigation": True,
    "show_toc_level": 2,
    "use_edit_page_button": False,
    "icon_links": [
        {
            "name": "yeast-GEM on GitHub",
            "url": "https://github.com/SysBioChalmers/yeast-GEM",
            "icon": "fa-brands fa-github",
            "type": "fontawesome",
        },
    ],
    "navbar_end": ["theme-switcher", "navbar-icon-links"],
    # One footer: the lab and the documentation of RAVEN and GECKO. The theme's
    # copyright and Sphinx version lines are left out.
    "footer_start": ["site-footer"],
    "footer_center": [],
    "footer_end": [],
    # The logo is a mascot without a wordmark, so the navbar adds the name and the
    # version or branch of the build as text.
    "logo": {
        "image_light": "_static/yeast-logo.png",
        "image_dark": "_static/yeast-logo-white.png",
        "text": f"yeast-GEM {build_label()}".strip(),
    },
}

html_context = {
    "default_mode": "auto",
}
