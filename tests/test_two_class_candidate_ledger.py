"""Focused validation for the observational two-class candidate ledger."""

import copy
import csv
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

import two_class_candidate_ledger as ledger
from pnab import bind
from tests.test_two_class_evaluator import CANDIDATE_360_VECTOR, evaluator_inputs
from tests.test_two_class_monte_carlo import MEP_SEED


def _runtime(steps=0, seed=9):
    runtime, backbone, bases, helical = evaluator_inputs()
    runtime.max_distance = 0.8
    runtime.num_steps = steps
    runtime.seed = seed
    runtime.num_candidates = 100
    runtime.monte_carlo_temperature = 300.0
    return runtime, backbone, bases, helical


def _metadata(host="host-a", commit="ced1cd250d16b3ccd564d2a5b1225bab83390621"):
    return {
        "source_platform": "pytest",
        "host_name": host,
        "operating_system": "test-os",
        "architecture": "x86_64",
        "repository_url": "https://example.test/pnab.git",
        "git_branch": "codex/ala-hexaplex",
        "git_commit": commit,
        "pnab_binding": {"path": "/host/pnab/bind.so", "repository_relative_path": "pnab/bind.so", "sha256": "a" * 64},
        "open_babel": {"version": "Open Babel test", "library_path": "/host/lib/libopenbabel.so", "library_sha256": "b" * 64,
                       "repository_relative_library_path": None},
    }


def _raw(step=0, initial=True, stage="none", accepted=True, unavailable_after=None):
    values = {
        "CYP_bond_kcal_per_mol": 0.5,
        "MEP_bond_kcal_per_mol": 0.6,
        "CYP_angle_kcal_per_mol": 2.0,
        "MEP_angle_kcal_per_mol": 2.5,
        "torsion_kcal_per_mol_per_nucleotide": 5.0,
        "vdw_kcal_per_mol_per_nucleotide": 50.0,
        "total_kcal_per_mol_per_nucleotide": -100.0,
    }
    order = ["CYP_bond", "MEP_bond", "CYP_angle", "MEP_angle", "torsion", "VDW", "total"]
    availability = {name: True for name in order}
    if unavailable_after is not None:
        cutoff = order.index(unavailable_after) + 1
        for name in order[cutoff:]:
            availability[name] = False
            key = {
                "CYP_bond": "CYP_bond_kcal_per_mol", "MEP_bond": "MEP_bond_kcal_per_mol",
                "CYP_angle": "CYP_angle_kcal_per_mol", "MEP_angle": "MEP_angle_kcal_per_mol",
                "torsion": "torsion_kcal_per_mol_per_nucleotide",
                "VDW": "vdw_kcal_per_mol_per_nucleotide", "total": "total_kcal_per_mol_per_nucleotide",
            }[name]
            values[key] = float("nan")
    vector = [float(step), 10.0, 20.0, 30.0]
    return {
        "proposal_index": step,
        "candidate_sequence_number": step + 1,
        "initial_seed": initial,
        "requested_angles_degrees": {"CYP": vector, "MEP": [40.0, 50.0, 60.0, 70.0]},
        "measured_angles_degrees": {"CYP": vector, "MEP": [40.0, 50.0, 60.0, 70.0]},
        "closure_distances_angstrom": {"CYP": 0.2, "MEP": 0.3},
        "energies": values,
        "metric_availability": availability,
        "first_failure_stage": stage,
        "accepted_under_current_rules": accepted,
    }


def _record(step=0, run_id="run-a", host="host-a", stage="none", accepted=True, unavailable_after=None):
    runtime = SimpleNamespace(
        energy_filter=[1.0, 3.0, 6.0, 100.0, 1000.0], max_distance=0.8,
        ff_type="MMFF94", seed=9, strand=["Y"] * 15,
        build_strand=[True] * 6,
    )
    helical = SimpleNamespace(h_rise=3.4, h_twist=-30.0)
    return ledger._build_record(
        _raw(step, step == 0, stage, accepted, unavailable_after), run_id=run_id,
        source_metadata=_metadata(host), runtime=runtime, helical=helical,
        timestamp_utc="2026-08-02T12:00:00Z",
        initial_vector=[0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0],
    )


def _write(path, records):
    path.write_text("".join(ledger._canonical_json(record) + "\n" for record in records))


def test_ledger_disabled_preserves_fixed_seed_result_and_writes_nothing(tmp_path):
    direct = bind.run_two_class_monte_carlo(*_runtime(25), CANDIDATE_360_VECTOR, MEP_SEED)
    wrapped = ledger.run_two_class_monte_carlo(
        *_runtime(25), CANDIDATE_360_VECTOR, MEP_SEED,
        ledger_options=ledger.LedgerOptions(enabled=False, output_path=tmp_path),
    )
    for key in ("proposals", "proposal_counts_by_class_and_rotor", "rollback_counts",
                "first_failure_distribution", "accepted_candidates"):
        assert wrapped[key] == direct[key]
    assert json.dumps(wrapped["proposal_trace"], sort_keys=True) == json.dumps(
        direct["proposal_trace"], sort_keys=True
    )
    assert "ledger_candidates" not in wrapped
    assert list(tmp_path.iterdir()) == []


def test_only_both_closure_gate_passers_are_captured():
    runtime, backbone, bases, helical = _runtime()
    result = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, CANDIDATE_360_VECTOR,
        CANDIDATE_360_VECTOR, "", True,
    )
    assert result["initial_first_failure_stage"] == "MEP_closure"
    assert result["ledger_candidates"] == []


def test_accepted_initial_entry_is_captured_without_extra_evaluation():
    runtime, backbone, bases, helical = _runtime()
    runtime.energy_filter = [1e20] * 5
    result = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, CANDIDATE_360_VECTOR, MEP_SEED, "", True,
    )
    assert len(result["ledger_candidates"]) == 1
    entry = result["ledger_candidates"][0]
    assert entry["initial_seed"] is True
    assert entry["proposal_index"] == 0
    assert entry["accepted_under_current_rules"] is True
    assert entry["first_failure_stage"] == "none"


@pytest.mark.parametrize("stage", ledger.PRODUCTION_FAILURE_ORDER)
def test_every_first_failure_stage_is_retained(stage):
    accepted = stage == "none"
    record = _record(stage=stage, accepted=accepted)
    assert record["outcome"]["first_failure_stage"] == stage
    assert record["outcome"]["accepted_under_current_rules"] is accepted
    assert record["outcome"]["reason"] == ("accepted" if accepted else f"failed:{stage}")


def test_unavailable_metrics_are_explicit_nulls_and_margins_are_correct():
    record = _record(stage="CYP_bond", accepted=False, unavailable_after="CYP_bond")
    assert record["metrics"]["cyp_seam_bond"] == {
        "evaluated": True, "value": 0.5, "threshold": 1.0,
        "margin": 0.5, "ratio": 0.5,
    }
    for name in ("mep_seam_bond", "maximum_class_seam_bond", "cyp_seam_angle", "mep_seam_angle",
                 "maximum_class_seam_angle", "torsion", "vdw", "total"):
        metric = record["metrics"][name]
        assert metric["evaluated"] is False
        assert metric["value"] is metric["margin"] is metric["ratio"] is None


@pytest.mark.parametrize(
    "ratio,expected",
    [(1.01, "<= 1.02"), (1.03, "> 1.02 and <= 1.05"), (1.08, "> 1.05 and <= 1.1"), (1.11, None)],
)
def test_configurable_near_miss_tiers(ratio, expected):
    record = _record(stage="CYP_bond", accepted=False, unavailable_after="CYP_bond")
    metric = record["metrics"]["cyp_seam_bond"]
    metric.update(value=ratio, margin=1.0 - ratio, ratio=ratio)
    assert ledger.classify_near_miss(record, (1.02, 1.05, 1.10)) == expected


def test_pareto_front_and_dominance_counts():
    records = [_record(step=i, accepted=True) for i in range(3)]
    objectives = ledger.PARETO_OBJECTIVES
    for name in objectives:
        records[0]["metrics"][name]["ratio"] = 0.5
        records[1]["metrics"][name]["ratio"] = 0.8
        records[2]["metrics"][name]["ratio"] = 0.6 if name == "torsion" else 0.4
    analysis = ledger.pareto_analysis(records)["accepted"]
    assert analysis["pareto_front_size"] == 2
    by_id = {item["candidate_id"]: item for item in analysis["candidates"]}
    assert by_id[records[1]["candidate_id"]]["dominance_count"] == 2
    assert by_id[records[0]["candidate_id"]]["number_of_candidates_dominated"] == 1


def test_wrapped_difference_and_deterministic_connected_component_clustering():
    assert ledger.wrapped_angular_difference(359, 1) == 2
    records = [_record(step=i) for i in (0, 4, 8)]
    for record, angle in zip(records, (0.0, 4.0, 8.0)):
        record["state"]["requested_eight_angle_vector_degrees"] = [angle] * 8
    analysis = ledger.clustering_analysis(records)
    assert analysis["2_degrees"]["cluster_count"] == 3
    assert analysis["5_degrees"]["cluster_count"] == 1  # 0--4--8 connected component
    assert analysis["10_degrees"]["cluster_count"] == 1
    assignment = analysis["5_degrees"]["assignments"]
    assert {item["cluster_id"] for item in assignment} == {min(r["candidate_id"] for r in records)}


def test_stable_record_ids_include_run_proposal_commit_and_seed():
    base = ledger.stable_record_id("run", 1, [1] * 4, [2] * 4, "commit", 9)
    assert base == ledger.stable_record_id("run", 1, [1] * 4, [2] * 4, "commit", 9)
    variants = {
        ledger.stable_record_id("other", 1, [1] * 4, [2] * 4, "commit", 9),
        ledger.stable_record_id("run", 2, [1] * 4, [2] * 4, "commit", 9),
        ledger.stable_record_id("run", 1, [1] * 4, [2] * 4, "other", 9),
        ledger.stable_record_id("run", 1, [1] * 4, [2] * 4, "commit", 10),
    }
    assert base not in variants and len(variants) == 4


def test_merge_order_independence_host_preservation_and_exact_deduplication(tmp_path):
    first = _record(run_id="run-a", host="wsl")
    second = _record(run_id="run-b", host="windows")
    left, right = tmp_path / "left.jsonl", tmp_path / "right.jsonl"
    _write(left, [first, second])
    _write(right, [copy.deepcopy(second)])
    forward = ledger.load_ledgers([left, right])
    reverse = ledger.load_ledgers([right, left])
    assert forward == reverse
    assert len(forward) == 2
    assert {record["host_name"] for record in forward} == {"wsl", "windows"}


def test_incompatible_schema_has_clear_error(tmp_path):
    record = _record()
    record["schema_version"] = "future_schema"
    path = tmp_path / "bad.jsonl"
    _write(path, [record])
    with pytest.raises(ledger.LedgerError, match="Incompatible ledger schema"):
        ledger.load_ledgers([path])


def test_csv_markdown_json_and_manifest_generation(tmp_path):
    source = tmp_path / "source.jsonl"
    output = tmp_path / "output"
    _write(source, [_record(), _record(step=1, stage="CYP_bond", accepted=False)])
    summary = ledger.build_reports([source], output)
    assert summary["candidate_count"] == 2
    assert {path.name for path in output.iterdir()} == {
        "candidates.jsonl", "run_manifest.json", "candidates.csv",
        "ranking_summary.json", "report.md",
    }
    with (output / "candidates.csv").open(newline="") as stream:
        assert len(list(csv.DictReader(stream))) == 2
    assert "Observational Two-Class Candidate Ledger Report" in (output / "report.md").read_text()
    assert json.loads((output / "run_manifest.json").read_text())["record_count"] == 2


def test_reporting_module_import_does_not_import_compiled_binding():
    root = Path(__file__).resolve().parents[1]
    command = (
        "import sys; import two_class_candidate_ledger; "
        "assert 'pnab' not in sys.modules and 'pnab.bind' not in sys.modules"
    )
    subprocess.run([sys.executable, "-c", command], cwd=root, check=True)
