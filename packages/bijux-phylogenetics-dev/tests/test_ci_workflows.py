from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = next(
    parent
    for parent in Path(__file__).resolve().parents
    if (parent / "packages").is_dir() and (parent / "configs").is_dir()
)
WORKFLOWS_DIR = REPO_ROOT / ".github" / "workflows"
EXPECTED_RELEASE_PACKAGES = {"bijux-phylogenetics", "phylogenetic"}
EXPECTED_VERIFY_PACKAGES = {
    "bijux-phylogenetics",
    "phylogenetic",
    "bijux-phylogenetics-dev",
}
EXPECTED_WORKFLOW_FILES = {
    "automerge-pr.yml",
    "bijux-std.yml",
    "ci.yml",
    "deploy-docs.yml",
    "documentation-qualification.yml",
    "dependency-notice.yml",
    "github-policy.yml",
    "pr-approval-policy.yml",
    "release-artifacts.yml",
    "release-ghcr.yml",
    "release-github.yml",
    "release-pypi.yml",
    "verify.yml",
}


def _workflow(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    assert isinstance(data, dict)
    workflow: dict[str, Any] = {}
    for key, value in data.items():
        normalized_key = "on" if key is True else key
        if isinstance(normalized_key, str):
            workflow[normalized_key] = value
    return workflow


def _as_dict(value: object) -> dict[str, Any]:
    return value if isinstance(value, dict) else {}


def _matrix_include(job: dict[str, Any]) -> list[dict[str, Any]]:
    strategy = _as_dict(job.get("strategy"))
    matrix = _as_dict(strategy.get("matrix"))
    include = matrix.get("include", [])
    return include if isinstance(include, list) else []


def _release_var(name: str) -> str:
    for line in (
        (REPO_ROOT / ".github" / "release.env").read_text(encoding="utf-8").splitlines()
    ):
        if line.startswith(f"{name}="):
            value = line.split("=", 1)[1].strip()
            return value.strip("'")
    raise AssertionError(f"missing release env variable: {name}")


def test_release_matrices_include_canonical_and_alias_packages() -> None:
    for variable in (
        "BIJUX_RELEASE_BUILD_MATRIX_JSON",
        "BIJUX_PYPI_PACKAGE_MATRIX_JSON",
        "BIJUX_GHCR_RELEASE_PACKAGE_MATRIX_JSON",
    ):
        matrix = json.loads(_release_var(variable))
        slugs = {entry["package_slug"] for entry in matrix}
        assert slugs == EXPECTED_RELEASE_PACKAGES


def test_release_pypi_matrix_relies_on_trusted_publish_defaults() -> None:
    matrix = json.loads(_release_var("BIJUX_PYPI_PACKAGE_MATRIX_JSON"))

    assert all(
        isinstance(entry, dict) and "publish_auth" not in entry for entry in matrix
    )


def test_verify_workflow_checks_canonical_alias_and_dev_packages() -> None:
    workflow = _workflow(WORKFLOWS_DIR / "verify.yml")
    jobs = _as_dict(workflow.get("jobs"))
    package_job = _as_dict(jobs.get("package"))
    package_inputs = _as_dict(package_job.get("with"))

    assert package_job.get("uses") == "./.github/workflows/ci.yml"

    include = _matrix_include(package_job)
    found = {entry["package_slug"] for entry in include if isinstance(entry, dict)}
    assert found == EXPECTED_VERIFY_PACKAGES

    runtime_entry = next(
        entry for entry in include if entry["package_slug"] == "bijux-phylogenetics"
    )
    assert runtime_entry["check_targets"] == (
        '["quality", "security", "api", "openapi-drift", "build", "sbom"]'
    )
    assert "test_targets" not in runtime_entry
    assert package_inputs["test_python_versions"] == (
        "${{ matrix.test_python_versions || '[\"3.11\"]' }}"
    )
    # Package profiles expose API/build checks; repository docs remain a root gate.
    assert package_inputs["check_targets"] == (
        '${{ matrix.check_targets || \'["quality", "security", '
        '"api", "build", "sbom"]\' }}'
    )


def test_workflow_directory_matches_the_shared_python_repository_surface() -> None:
    found = {path.name for path in WORKFLOWS_DIR.glob("*.yml")}
    assert found == EXPECTED_WORKFLOW_FILES


def test_dependency_proposals_have_only_a_read_only_owner_notice() -> None:
    notice = _workflow(WORKFLOWS_DIR / "dependency-notice.yml")
    assert set(_as_dict(notice.get("on"))) == {"pull_request_target"}
    assert notice["permissions"] == {"contents": "read"}
    assert set(notice["jobs"]) == {"notice"}
    job = notice["jobs"]["notice"]
    assert job["name"] == "dependency / owner review notice"
    assert job["if"] == (
        "${{ github.event.pull_request.user.login == 'dependabot[bot]' || "
        "(github.event.pull_request.user.login == 'github-actions[bot]' && "
        "github.event.pull_request.head.ref == 'automation/dependency-lock-refresh') "
        "}}"
    )
    assert job["timeout-minutes"] == 1
    assert all("uses" not in step for step in job["steps"])
    retired = _workflow(WORKFLOWS_DIR / "automerge-pr.yml")
    assert set(_as_dict(retired.get("on"))) == {"workflow_dispatch"}
