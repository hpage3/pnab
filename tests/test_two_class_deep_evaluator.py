"""Focused tests for the offline two-class deep evaluator."""

import copy
import importlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

import two_class_deep_evaluator as deep


def metric(value, threshold=10.0, evaluated=True):
    return {"evaluated": evaluated, "value": value if evaluated else None,
            "threshold": threshold, "margin": threshold - value if evaluated else None,
            "ratio": value / threshold if evaluated else None}


def source_record(identifier="r1", accepted=False, stage="CYP_bond", offset=0.0):
    thresholds = {
        "cyp_closure": 0.8, "mep_closure": 0.8, "maximum_class_closure": 0.8,
        "cyp_seam_bond": 1.0, "mep_seam_bond": 1.0, "maximum_class_seam_bond": 1.0,
        "cyp_seam_angle": 3.0, "mep_seam_angle": 3.0, "maximum_class_seam_angle": 3.0,
        "torsion": 6.0, "vdw": 100.0, "total": 1000.0,
    }
    metrics = {name: metric(0.5 * threshold, threshold) for name, threshold in thresholds.items()}
    if not accepted:
        metrics["cyp_seam_bond"] = metric(1.2, 1.0)
        for name in ("mep_seam_bond", "maximum_class_seam_bond", "mep_seam_angle",
                     "maximum_class_seam_angle", "torsion", "vdw", "total"):
            metrics[name] = metric(0.0, thresholds[name], False)
    cyp = [1.0 + offset, 2.0, 3.0, 4.0]
    mep = [5.0, 6.0, 7.0, 8.0]
    return {
        "schema_version": deep.SOURCE_SCHEMA, "record_id": identifier,
        "candidate_id": f"run:{identifier}", "run_id": "run", "source_platform": "WSL",
        "host_name": "source-host", "operating_system": "Linux", "architecture": "x86_64",
        "git_commit": "source-commit", "git_branch": "source-branch", "force_field": "MMFF94",
        "run_seed": 9, "proposal_step": int(offset), "candidate_sequence_number": int(offset) + 1,
        "timestamp_utc": "2026-01-01T00:00:00Z", "initial_seed": offset == 0,
        "pnab_binding": {}, "open_babel": {},
        "model": {"chain_length": 15, "strand_assignment": ["CYP", "MEP"] * 3,
                  "helical_rise_angstrom": 3.4, "helical_twist_degrees": -30.0,
                  "max_distance_threshold_angstrom": 0.8,
                  "energy_thresholds": {"seam_bond_kcal_per_mol": 1.0,
                    "seam_angle_kcal_per_mol": 3.0,
                    "torsion_kcal_per_mol_per_nucleotide": 6.0,
                    "vdw_kcal_per_mol_per_nucleotide": 100.0,
                    "total_kcal_per_mol_per_nucleotide": 1000.0}},
        "state": {"requested_cyp_vector_degrees": cyp, "measured_cyp_vector_degrees": cyp,
                  "requested_mep_vector_degrees": mep, "measured_mep_vector_degrees": mep,
                  "requested_eight_angle_vector_degrees": cyp + mep,
                  "maximum_wrapped_component_distance_to_initial_seed_degrees": offset},
        "metrics": metrics,
        "outcome": {"first_failure_stage": stage, "accepted_under_current_rules": accepted,
                    "duplicate_under_current_production_rule": None,
                    "duplicate_rule_reason": "not_applicable", "reason": "fixture"},
    }


def evaluator_result(cyp_bond=1.2, mep_bond=2.0, torsion=7.0):
    return {
        "requested_angles_degrees": {"CYP": [1, 2, 3, 4], "MEP": [5, 6, 7, 8]},
        "measured_angles_degrees": {"CYP": [1, 2, 3, 4], "MEP": [5, 6, 7, 8]},
        "closure_distances_angstrom": {"CYP": 0.2, "MEP": 0.3},
        "class_seam_energies": {"CYP_bond_kcal_per_mol": cyp_bond,
            "MEP_bond_kcal_per_mol": mep_bond,
            "maximum_class_bond_kcal_per_mol": max(cyp_bond, mep_bond),
            "CYP_angle_kcal_per_mol": 2.0, "MEP_angle_kcal_per_mol": 4.0,
            "maximum_class_angle_kcal_per_mol": 4.0},
        "whole_system_energies": {"torsion_kcal_per_mol_per_nucleotide": torsion,
            "vdw_kcal_per_mol_per_nucleotide": 50.0,
            "total_kcal_per_mol_per_nucleotide": -20.0},
        "metric_availability": {"CYP_bond": True, "MEP_bond": True,
            "CYP_angle": True, "MEP_angle": True, "torsion": True, "vdw": True, "total": True},
    }


def job(record):
    return {"record": record, "model": {}, "root": ".", "source_ledger_sha256": "lh",
            "source_manifest_sha256": "mh", "repository_branch": "branch",
            "repository_commit": "commit", "evaluator_commit": "commit",
            "evaluation_timestamp_utc": "2026-01-02T00:00:00Z", "input_hashes": {"a": "h"},
            "enriched_record_id": "e-" + record["record_id"]}


@pytest.fixture
def patched_evaluator(monkeypatch):
    monkeypatch.setattr(deep, "_make_inputs", lambda model, root: ())
    import pnab.bind as bind
    monkeypatch.setattr(bind, "evaluate_two_class", lambda *args: evaluator_result())


def test_source_fields_remain_unchanged_and_complete_metrics(patched_evaluator):
    source = source_record(); before = copy.deepcopy(source)
    enriched = deep._evaluate_job(job(source))
    assert source == before == enriched["source_record"]
    assert enriched["source_outcome"]["metrics"] == before["metrics"]
    assert enriched["deep_evaluation"]["succeeded"] is True
    assert set(enriched["deep_evaluation"]["metrics"]) == set(deep.METRICS)
    assert all(item["evaluated"] for item in enriched["deep_evaluation"]["metrics"].values())


def test_source_and_replay_first_failure_and_agreement(patched_evaluator):
    enriched = deep._evaluate_job(job(source_record()))
    assert enriched["source_outcome"]["first_failure_stage"] == "CYP_bond"
    assert enriched["deep_evaluation"]["replay_first_failure_stage"] == "CYP_bond"
    assert enriched["deep_evaluation"]["agrees_with_source_outcome"] is True


def test_controlled_disagreement_detection(monkeypatch):
    monkeypatch.setattr(deep, "_make_inputs", lambda model, root: ())
    import pnab.bind as bind
    monkeypatch.setattr(bind, "evaluate_two_class", lambda *args: evaluator_result(cyp_bond=0.2, mep_bond=0.3, torsion=2.0))
    enriched = deep._evaluate_job(job(source_record()))
    assert enriched["deep_evaluation"]["replay_accepted"] is False  # MEP angle is deliberately high.
    assert enriched["deep_evaluation"]["replay_first_failure_stage"] == "MEP_angle"
    assert enriched["deep_evaluation"]["disagreement_reason"].startswith("first_failure_disagrees")


def test_deterministic_enriched_record_id():
    source = source_record(); identity = {"molecular_input_hashes": {"a": "b"}, "force_field": "MMFF94", "helical_parameters": {}, "topology_metadata": {}}
    assert deep.enriched_record_id(source, "commit", identity) == deep.enriched_record_id(copy.deepcopy(source), "commit", copy.deepcopy(identity))
    assert deep.enriched_record_id(source, "other", identity) != deep.enriched_record_id(source, "commit", identity)


def test_failed_evaluation_has_null_metrics_and_batch_can_continue(monkeypatch):
    monkeypatch.setattr(deep, "_make_inputs", lambda model, root: ())
    import pnab.bind as bind
    calls = iter((RuntimeError("controlled"), evaluator_result()))
    def evaluate(*args):
        value = next(calls)
        if isinstance(value, Exception): raise value
        return value
    monkeypatch.setattr(bind, "evaluate_two_class", evaluate)
    failed, passed = [deep._evaluate_job(job(source_record(name, offset=i))) for i, name in enumerate(("bad", "good"))]
    assert failed["deep_evaluation"]["succeeded"] is False
    assert all(item["value"] is None and not item["evaluated"] for item in failed["deep_evaluation"]["metrics"].values())
    assert passed["deep_evaluation"]["succeeded"] is True


def rows():
    return [{"record": source_record("accepted", True, "none", 0)},
            {"record": source_record("bond", False, "CYP_bond", 1)},
            {"record": source_record("angle", False, "CYP_angle", 2)}]


def test_selection_accepted_rejected_failure_and_record_id():
    assert [r["record"]["record_id"] for r in deep.select_records(rows(), "accepted")] == ["accepted"]
    assert len(deep.select_records(rows(), "rejected")) == 2
    assert [r["record"]["record_id"] for r in deep.select_records(rows(), failure_stages=["CYP_angle"])] == ["angle"]
    assert [r["record"]["record_id"] for r in deep.select_records(rows(), record_ids=["bond"])] == ["bond"]


def test_near_miss_and_top_n_selection():
    fixture = rows()
    fixture[1]["record"]["metrics"]["cyp_seam_bond"] = metric(1.05, 1.0)
    fixture[2]["record"]["metrics"]["cyp_seam_bond"] = metric(1.2, 1.0)
    assert [r["record"]["record_id"] for r in deep.select_records(fixture, near_miss_max_ratio=1.1)] == ["bond"]
    selected = deep.select_records(fixture, top_n=2, sort_field="proposal_step")
    assert [r["record"]["record_id"] for r in selected] == ["accepted", "bond"]


def enriched(identifier, accepted, values, vector=None):
    source = source_record(identifier, accepted, "none" if accepted else "CYP_bond")
    metrics = {name: metric(values.get(name, 0.5), 1.0) for name in deep.METRICS}
    source["state"]["requested_eight_angle_vector_degrees"] = vector or [0.0] * 8
    return {"schema_version": deep.ENRICHED_SCHEMA, "source_record_id": identifier,
            "enriched_record_id": identifier, "source_run_id": "run", "source_record": source,
            "source_outcome": {"accepted": accepted},
            "deep_evaluation": {"succeeded": True, "metrics": metrics, "replay_accepted": accepted,
                "replay_first_failure_stage": "none" if accepted else "CYP_bond",
                "runtime_seconds": 0.0,
                "agrees_with_source_outcome": True, "disagreement_reason": None,
                "additional_later_defects": [], "source_first_failure_remains_worst_defect": False,
                "later_metric_worse_than_source_first_failure": False},
            "ranking": {"worst_normalized_ratio": None, "minimum_threshold_margin": None,
                "pareto_front_member": False, "dominance_count": None, "number_dominated": None,
                "cluster_id_2_degrees": None, "cluster_id_5_degrees": None,
                "cluster_id_10_degrees": None,
                "maximum_wrapped_angular_distance_from_source_initial_seed_degrees": 0.0}}


def test_complete_ranking_accepted_separation_and_six_objective_pareto():
    good = enriched("good", True, {})
    bad = enriched("bad", False, {name: 2.0 for name in deep.OBJECTIVES})
    summary = deep._annotate([bad, good])
    assert len(summary["pareto"]["objectives"]) == 6
    assert summary["pareto"]["front_enriched_record_ids"] == ["good"]
    assert good["ranking"]["number_dominated"] == 1
    assert summary["rankings"]["source_accepted"]["by_worst_normalized_ratio"] == ["good"]
    assert summary["rankings"]["source_rejected"]["by_worst_normalized_ratio"] == ["bad"]


def test_clustering_at_all_required_thresholds():
    records = [enriched("a", True, {}, [0.0] * 8), enriched("b", True, {}, [1.0] * 8), enriched("c", True, {}, [7.0] * 8)]
    summary = deep._annotate(records)
    assert summary["clustering"]["2_degrees"]["cluster_count"] == 2
    assert summary["clustering"]["5_degrees"]["cluster_count"] == 2
    assert summary["clustering"]["10_degrees"]["cluster_count"] == 1


def test_output_order_is_deterministic_for_worker_result_order(tmp_path):
    first = [enriched("b", False, {}), enriched("a", True, {})]
    second = list(reversed(copy.deepcopy(first)))
    deep._write_outputs(first, tmp_path / "one")
    deep._write_outputs(second, tmp_path / "two")
    assert (tmp_path / "one/enriched_candidates.jsonl").read_text() == (tmp_path / "two/enriched_candidates.jsonl").read_text()


def test_workers_one_and_two_produce_same_record_order(monkeypatch, tmp_path):
    fixture_rows = [{"record": source_record("b", False, "CYP_bond", 1), "manifest": {}},
                    {"record": source_record("a", True, "none", 0), "manifest": {}}]
    monkeypatch.setattr(deep, "_canonical_model", lambda record, manifest: {})
    monkeypatch.setattr(deep, "_model_identity", lambda model, root: ({}, {}))
    monkeypatch.setattr(deep, "enriched_record_id", lambda record, commit, identity: record["record_id"])
    monkeypatch.setattr(deep, "_evaluate_job", lambda item: enriched(item["record"]["record_id"], item["record"]["outcome"]["accepted_under_current_rules"], {}))
    class SerialExecutor:
        def __init__(self, max_workers): pass
        def __enter__(self): return self
        def __exit__(self, *args): pass
        def map(self, function, items): return map(function, items)
    monkeypatch.setattr(deep, "ProcessPoolExecutor", SerialExecutor)
    deep.deep_evaluate(fixture_rows, tmp_path / "one", tmp_path, workers=1,
                       evaluation_timestamp="2026-01-01T00:00:00Z")
    deep.deep_evaluate(fixture_rows, tmp_path / "two", tmp_path, workers=2,
                       evaluation_timestamp="2026-01-01T00:00:00Z")
    assert (tmp_path / "one/enriched_candidates.jsonl").read_text() == (tmp_path / "two/enriched_candidates.jsonl").read_text()


def test_merge_order_independence_dedup_and_cross_host_provenance(tmp_path):
    a, b = enriched("a", True, {}), enriched("b", False, {})
    a["source_record"]["host_name"] = "WSL-host"; b["source_record"]["host_name"] = "Windows-host"
    left = tmp_path / "left.jsonl"; right = tmp_path / "right.jsonl"
    left.write_text(json.dumps(b) + "\n" + json.dumps(a) + "\n")
    right.write_text(json.dumps(a) + "\n")
    assert [r["enriched_record_id"] for r in deep.load_enriched([left, right])] == ["a", "b"]
    assert [r["enriched_record_id"] for r in deep.load_enriched([right, left])] == ["a", "b"]
    assert {r["source_record"]["host_name"] for r in deep.load_enriched([left])} == {"WSL-host", "Windows-host"}


def test_incompatible_enriched_schema_rejected(tmp_path):
    path = tmp_path / "bad.jsonl"; path.write_text('{"schema_version":"future"}\n')
    with pytest.raises(deep.DeepEvaluatorError, match="Incompatible enriched schema"):
        deep.load_enriched([path])


def test_report_only_without_importing_compiled_binding(tmp_path):
    path = tmp_path / "input.jsonl"; path.write_text(json.dumps(enriched("a", True, {})) + "\n")
    code = ("import sys, two_class_deep_evaluator as d; "
            f"d.report_only([{str(path)!r}], {str(tmp_path / 'out')!r}); "
            "assert 'pnab.bind' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True, cwd=Path(__file__).resolve().parents[1])


def test_all_output_formats_are_generated(tmp_path):
    deep._write_outputs([enriched("a", True, {})], tmp_path)
    for name in ("enriched_candidates.jsonl", "enriched_run_manifest.json",
                 "enriched_candidates.csv", "enriched_ranking_summary.json", "enriched_report.md"):
        assert (tmp_path / name).is_file()
