"""The release-tag check reads VERSION exactly as the build does.

When a tag `v*` is pushed, .github/workflows/release-tag.yml runs
code/cmake/read-version.cmake, the script that code/CMakeLists.txt includes,
with the tag to compare. These tests run that script on VERSION files the
build accepts and refuses, and with tags that do and do not match.
"""

from __future__ import annotations

import shutil

import pytest

SCRIPT = "code/cmake/read-version.cmake"


@pytest.fixture(scope="module")
def cmake() -> str:
    path = shutil.which("cmake")
    if path is None:
        pytest.skip("cmake is not installed")
    return path


@pytest.fixture
def check_tag(cmake, run, repo_root, tmp_path):
    """Run the check as the workflow does, on a VERSION file with this text."""
    def _check(version_text: str, tag: str):
        version_file = tmp_path / "VERSION"
        version_file.write_bytes(version_text.encode())
        return run([cmake, f"-DCNETA_VERSION_FILE={version_file}",
                    f"-DCNETA_CHECK_TAG={tag}", "-P", repo_root / SCRIPT])
    return _check


@pytest.mark.parametrize("text", ["2.0.0\n", "2.0.0", "2.0.0\r\n", "  2.0.0  \n"],
                         ids=["newline", "no-newline", "crlf", "spaces-at-ends"])
def test_a_tag_that_matches_version_passes(check_tag, text):
    result = check_tag(text, "v2.0.0")
    assert result.returncode == 0, str(result)


@pytest.mark.parametrize("text", ["2. 0.0\n", "2.0.\n0\n", "v2.0.0\n", "2.0\n", "\n2.0.0\n", ""],
                         ids=["inner-space", "split-over-lines", "v-prefix",
                              "two-parts", "blank-first-line", "empty"])
def test_a_version_the_build_refuses_fails_the_check(check_tag, text):
    """Removing every space, as the first version of the check did, turned
    "2. 0.0" and "2.0." + "0" on the next line into 2.0.0; the build refuses
    both."""
    result = check_tag(text, "v2.0.0")
    assert result.returncode != 0, str(result)
    assert "MAJOR.MINOR.PATCH" in result.stdout + result.stderr, str(result)


@pytest.mark.parametrize("tag", ["v2.0.1", "2.0.0", "v2.0.0-rc1", "v2.0"])
def test_a_tag_that_differs_from_version_fails(check_tag, tag):
    result = check_tag("2.0.0\n", tag)
    assert result.returncode != 0, str(result)
    assert "does not match VERSION" in result.stdout + result.stderr, str(result)


def test_the_build_and_the_workflow_use_the_same_script(repo_root):
    assert "cmake/read-version.cmake" in (repo_root / "code/CMakeLists.txt").read_text()
    workflow = (repo_root / ".github/workflows/release-tag.yml").read_text()
    assert f"-P {SCRIPT}" in workflow
