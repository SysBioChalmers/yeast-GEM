"""The history.md handling of the release script."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_SCRIPT = Path(__file__).resolve().parents[1] / "release" / "increase_version.py"


@pytest.fixture(scope="module")
def release():
    spec = importlib.util.spec_from_file_location("increase_version", _SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


UNRELEASED = """# History

### Unreleased:
- Fixes:
  - A fix. (PR #1)

### yeast 9.1.1:
- Features:
  - A feature. (PR #0)
"""


def test_unreleased_entries_are_ready(release):
    release._check_history(UNRELEASED, "9.1.2")


def test_unreleased_heading_becomes_release_heading(release):
    text = release._name_release(UNRELEASED, "9.1.2")
    assert "### Unreleased" not in text
    assert text.index("### yeast 9.1.2:") < text.index("### yeast 9.1.1:")
    assert "  - A fix. (PR #1)" in text


def test_heading_without_colon_is_accepted(release):
    text = UNRELEASED.replace("### Unreleased:", "### Unreleased")
    release._check_history(text, "9.1.2")
    assert "### yeast 9.1.2:\n" in release._name_release(text, "9.1.2")


def test_release_heading_written_by_hand(release):
    text = UNRELEASED.replace("### Unreleased:", "### yeast 9.1.2:")
    release._check_history(text, "9.1.2")
    assert release._name_release(text, "9.1.2") == text


def test_empty_unreleased_section_fails(release):
    text = "# History\n\n### Unreleased:\n\n### yeast 9.1.1:\n- Features:\n"
    with pytest.raises(SystemExit, match=r"no entries for 9\.1\.2"):
        release._check_history(text, "9.1.2")


def test_no_heading_fails(release):
    text = UNRELEASED.replace("### Unreleased:", "### yeast 9.1.0:")
    with pytest.raises(SystemExit, match=r"no entries for 9\.1\.2"):
        release._check_history(text, "9.1.2")


def test_both_headings_fail(release):
    text = UNRELEASED + "\n### yeast 9.1.2:\n- Fixes:\n"
    with pytest.raises(SystemExit, match="both"):
        release._check_history(text, "9.1.2")
