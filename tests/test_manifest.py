"""The run manifest: what the numbers in results/ were produced from."""
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def mm():
    spec = importlib.util.spec_from_file_location("make_manifest", ROOT / "scripts" / "make_manifest.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["make_manifest"] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def project(tmp_path):
    """A small git repository with one input and one output."""
    (tmp_path / "data").mkdir()
    (tmp_path / "results").mkdir()
    (tmp_path / "data" / "library.jdx").write_text("##TITLE=fixture\n", encoding="utf-8")
    (tmp_path / "results" / "queries.csv").write_text("status\nnovel\n", encoding="utf-8")
    run = lambda *a: subprocess.run(["git", *a], cwd=tmp_path, capture_output=True, check=True)
    run("init", "-q")
    run("config", "user.email", "test@example.invalid")
    run("config", "user.name", "test")
    run("add", "-A")
    run("commit", "-qm", "fixture")
    return tmp_path


def test_the_manifest_records_the_commit(mm, project):
    manifest = mm.build(project, project / "data", project / "results")
    assert manifest["repository"]["commit"]
    assert len(manifest["repository"]["commit"]) == 40


def test_a_clean_tree_is_reported_clean(mm, project):
    assert mm.build(project, project / "data", project / "results")["repository"]["clean"] is True


def test_an_uncommitted_change_is_reported(mm, project):
    (project / "results" / "queries.csv").write_text("status\nknown\n", encoding="utf-8")
    repo = mm.build(project, project / "data", project / "results")["repository"]
    assert repo["clean"] is False
    assert "results/queries.csv" in repo["modified"]


def test_inputs_and_outputs_are_listed_with_checksums(mm, project):
    manifest = mm.build(project, project / "data", project / "results")
    assert [f["path"] for f in manifest["inputs"]] == ["data/library.jdx"]
    assert [f["path"] for f in manifest["outputs"]] == ["results/queries.csv"]
    assert all(len(f["sha256"]) == 64 for f in manifest["inputs"] + manifest["outputs"])


def test_the_checksum_changes_when_a_file_changes(mm, project):
    before = mm.build(project, project / "data", project / "results")["inputs"][0]["sha256"]
    (project / "data" / "library.jdx").write_text("##TITLE=changed\n", encoding="utf-8")
    after = mm.build(project, project / "data", project / "results")["inputs"][0]["sha256"]
    assert before != after


def test_the_checksum_is_stable_across_runs(mm, project):
    first = mm.build(project, project / "data", project / "results")["inputs"]
    second = mm.build(project, project / "data", project / "results")["inputs"]
    assert first == second


def test_missing_directories_are_not_an_error(mm, tmp_path):
    manifest = mm.build(tmp_path, tmp_path / "data", tmp_path / "results")
    assert manifest["inputs"] == [] and manifest["outputs"] == []


def test_the_environment_is_recorded(mm, project):
    env = mm.build(project, project / "data", project / "results")["environment"]
    assert env["python"].startswith(str(sys.version_info.major))
    assert "matplotlib" in env["packages"]


def test_git_internals_are_not_inventoried(mm, project):
    manifest = mm.build(project, project / "data", project / "results")
    assert not any(".git" in f["path"] for f in manifest["inputs"] + manifest["outputs"])


def test_the_manifest_is_written_as_json(mm, project, capsys):
    out = project / "results" / "manifest.json"
    mm.main(["--root", str(project), "--data", str(project / "data"),
             "--results", str(project / "results"), "--out", str(out)])
    written = json.loads(out.read_text(encoding="utf-8"))
    assert set(written) == {"written", "repository", "environment", "inputs", "outputs"}
    assert "commit" in capsys.readouterr().out


def test_a_modified_tree_warns_on_stderr(mm, project, capsys):
    (project / "results" / "queries.csv").write_text("changed\n", encoding="utf-8")
    mm.main(["--root", str(project), "--data", str(project / "data"),
             "--results", str(project / "results"), "--out", str(project / "m.json")])
    assert "WARNING" in capsys.readouterr().err
