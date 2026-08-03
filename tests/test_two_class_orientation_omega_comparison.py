"""Focused tests for the bounded report-only comparison."""

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

import two_class_orientation_omega_comparison as comparison


METRIC_NAMES = (
    "cyp_closure", "mep_closure", "maximum_class_closure",
    "cyp_seam_bond", "mep_seam_bond", "maximum_class_seam_bond",
    "cyp_seam_angle", "mep_seam_angle", "maximum_class_seam_angle",
    "torsion", "vdw", "total",
)


def metric(value, threshold=10.0, evaluated=True):
    return {"evaluated": evaluated, "value": value if evaluated else None,
            "threshold": threshold, "margin": threshold - value if evaluated else None,
            "ratio": value / threshold if evaluated else None}


def endpoint(class_name, offset):
    return {
        "positional_closure": {"available": True, "distance_angstrom": .2 + offset},
        "tangent": {"available": True, "reason": "", "unsigned_angle_degrees": 100 + offset},
        "nh_direction": {"available": True, "reason": "", "unsigned_angle_degrees": 50 + offset},
        "plane_normals": {"available": True, "reason": "", "orientation_insensitive_angle_degrees": 40 + offset},
        "endpoint_frames": {"available": True, "reason": "", "rotation_angle_degrees": 80 + offset},
        "post_assembly_context": {
            "periodic_omega_degrees": 148.382272 if class_name == "CYP" else -158.398722,
            "periodic_omega_trans_deviation_degrees": (31.617728 if class_name == "CYP" else 21.601278) + offset,
            "seam_N_double_prime_CA_bond_length_angstrom": 1.45 + offset / 100,
            "C_prime_N_double_prime_CA_angle_degrees": 117 + offset,
            "N_double_prime_CA_C_angle_degrees": 101 + offset,
            "seam_nitrogen_pyramidalization": None,
            "seam_nitrogen_pyramidalization_reason": "not exposed by fixture",
        },
    }


def enriched(index, accepted=False):
    source_metrics = {name: metric(.5) for name in METRIC_NAMES}
    stage = "none" if accepted else "CYP_bond"
    if not accepted:
        source_metrics["cyp_seam_bond"] = metric(2.0, 1.0)
    deep_metrics = {name: metric(.5) for name in METRIC_NAMES}
    deep_metrics["cyp_seam_bond"] = metric(.5 if accepted else 2.0, 1.0)
    return {
        "schema_version": "two_class_candidate_enriched_ledger_v1",
        "source_record_id": f"record-{index}", "evaluator_commit": "commit", "repository_branch": "branch",
        "model_provenance": {"molecular_input_hashes": {"input.pdb": "abc"}},
        "source_outcome": {"accepted": accepted, "first_failure_stage": stage},
        "source_record": {
            "record_id": f"record-{index}", "candidate_id": f"run:{index}", "proposal_step": index,
            "initial_seed": accepted,
            "model": {"helical_rise_angstrom": 3.4, "helical_twist_degrees": -30.0},
            "open_babel": {"version": "Open Babel fixture"}, "force_field": "MMFF94",
            "metrics": source_metrics,
        },
        "deep_evaluation": {
            "succeeded": True, "error": None, "metrics": deep_metrics,
            "replay_accepted": accepted, "replay_first_failure_stage": stage,
            "agrees_with_source_outcome": True, "additional_later_defects": [],
            "later_metric_worse_than_source_first_failure": False,
            "endpoint_orientation_geometry": {"evaluated": True, "class_results": {
                "CYP": endpoint("CYP", float(index)), "MEP": endpoint("MEP", float(index) / 2)}},
        },
        "ranking": {"worst_normalized_ratio": .5 if accepted else 2.0},
    }


def five_records():
    return [enriched(0, True), *(enriched(i) for i in range(1, 5))]


def write_fixture(tmp_path):
    ledger = tmp_path / "candidates.jsonl"
    ledger.write_text("fixture-ledger\n", encoding="utf-8")
    digest = hashlib.sha256(ledger.read_bytes()).hexdigest()
    manifest = tmp_path / "run_manifest.json"
    manifest.write_text(json.dumps({"record_count": 5, "artifacts": {"ledger": {"sha256": digest}}}), encoding="utf-8")
    enriched_path = tmp_path / "enriched.jsonl"
    enriched_path.write_text("".join(json.dumps(r) + "\n" for r in five_records()), encoding="utf-8")
    return enriched_path, ledger, manifest


def test_deterministic_selection_requires_exact_five_and_semantics():
    selected = comparison.select_bounded_records(list(reversed(five_records())))
    assert len(selected) == 5
    with pytest.raises(comparison.ComparisonError, match="exactly five"):
        comparison.select_bounded_records(selected[:4])
    invalid = copy.deepcopy(selected)
    next(r for r in invalid if r["source_record"]["initial_seed"])["source_outcome"]["accepted"] = False
    with pytest.raises(comparison.ComparisonError, match="one accepted seed"):
        comparison.select_bounded_records(invalid)


def test_comparison_table_is_stable_and_preserves_source_replay_semantics():
    records = comparison.select_bounded_records(five_records())
    one, classes_one = comparison.comparison_rows(records)
    two, classes_two = comparison.comparison_rows(copy.deepcopy(records))
    assert one == two and classes_one == classes_two
    assert all(row["source_first_failure_stage"] == row["replay_first_failure_stage"] for row in one)
    assert all(row["source_accepted"] == row["replay_accepted"] for row in one)
    assert all(row["source_replay_agreement"] for row in one)
    assert classes_one[0]["seam_nitrogen_pyramidalization"] is None
    assert classes_one[0]["seam_nitrogen_pyramidalization_available"] is False
    assert classes_one[0]["seam_local_minimum_nonbonded_distance_angstrom"] is None


def test_exploratory_rank_handles_ties_without_p_values():
    result = comparison.exploratory_rank([1, 1, 2, 3, 4], [4, 3, 2, 1, 1])
    assert result["n"] == 5
    assert result["ties"]["x_tied_groups"] == 1
    assert result["ties"]["y_tied_groups"] == 1
    assert "p_value" not in result
    assert result["exact_pair_ordering"]["discordant"] > 0


def test_report_only_regeneration_is_stable_and_does_not_import_binding(tmp_path, monkeypatch):
    enriched_path, ledger, manifest = write_fixture(tmp_path)
    monkeypatch.setattr(comparison, "make_plots", lambda rows, output: [])
    first = tmp_path / "first"; second = tmp_path / "second"
    comparison.generate(enriched_path, first, ledger, manifest, Path(__file__).resolve().parents[1], "fixture", "2026-01-01T00:00:00Z")
    comparison.generate(enriched_path, second, ledger, manifest, Path(__file__).resolve().parents[1], "fixture", "2026-01-01T00:00:00Z")
    for name in ("enriched_candidates.jsonl", "comparison_table.csv", "class_metric_table.csv",
                 "pairwise_ordering.csv", "exploratory_rank_summary.json", "report.md"):
        assert (first / name).read_bytes() == (second / name).read_bytes()
    code = ("import sys, two_class_orientation_omega_comparison as c; "
            f"c.generate({str(enriched_path)!r}, {str(tmp_path / 'subprocess')!r}, {str(ledger)!r}, "
            f"{str(manifest)!r}, {str(Path(__file__).resolve().parents[1])!r}, 'fixture'); "
            "assert 'pnab.bind' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True, cwd=Path(__file__).resolve().parents[1])
