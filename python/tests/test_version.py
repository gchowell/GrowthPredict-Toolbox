"""One version number: CITATION.cff, pyproject.toml, the package and the changelog agree."""
import os
import re

import pytest

import growthpredict as gp

PYTHON_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(PYTHON_DIR)


def _read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def _repository_file(name):
    path = os.path.join(ROOT, name)
    if not os.path.isfile(path):
        pytest.skip("%s is not next to the python folder (installed outside the repository)" % name)
    return _read(path)


def test_pyproject_matches_package():
    found = re.search(r'(?m)^version\s*=\s*"([^"]+)"', _read(os.path.join(PYTHON_DIR, "pyproject.toml")))
    assert found and found.group(1) == gp.__version__


def test_citation_matches_package():
    found = re.search(r'(?m)^version:\s*"?v?([^"\s]+)"?', _repository_file("CITATION.cff"))
    assert found and found.group(1) == gp.__version__


def test_changelog_starts_with_this_version():
    found = re.search(r"(?m)^## v(\S+) \(", _repository_file("CHANGELOG.md"))
    assert found, "CHANGELOG.md has no release heading"
    assert found.group(1) == gp.__version__
