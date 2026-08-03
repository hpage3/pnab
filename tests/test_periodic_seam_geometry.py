"""Focused correctness tests for opt-in all-seam periodic peptide geometry."""

import json
import math

import pytest

import two_class_candidate_ledger as ledger
from pnab import bind
from tests.test_two_class_evaluator import CANDIDATE_360_VECTOR, evaluator_inputs
from tests.test_two_class_monte_carlo import MEP_SEED


@pytest.fixture(scope="module")
def accepted_seed_geometry():
    result = bind.evaluate_two_class(
        *evaluator_inputs(), CANDIDATE_360_VECTOR, MEP_SEED, True
    )
    return result["periodic_seam_geometry"]


def test_exact_omega_and_separately_labeled_phi_quartets(accepted_seed_geometry):
    for seam in accepted_seed_geometry["seams"]:
        omega = seam["periodic_omega"]
        phi = seam["periodic_phi"]
        assert omega["label"] == "periodic_omega"
        assert omega["atom_names"] == ["CA'", "C'", "N''", "CA"]
        assert phi["label"] == "periodic_phi"
        assert phi["atom_names"] == ["C'", "N''", "CA", "C"]
        assert len(set(omega["atom_indices"])) == 4
        assert len(set(phi["atom_indices"])) == 4


def test_accepted_seed_values_counts_and_regular_replication(accepted_seed_geometry):
    geometry = accepted_seed_geometry
    assert geometry["seam_count"] == 84
    summaries = geometry["summaries"]
    assert summaries["class_counts"] == {"CYP": 42, "MEP": 42}
    assert summaries["strand_counts"] == {letter: 14 for letter in "ABCDEF"}
    cyp = [s["periodic_omega"]["signed_degrees"] for s in geometry["seams"] if s["class"] == "CYP"]
    mep = [s["periodic_omega"]["signed_degrees"] for s in geometry["seams"] if s["class"] == "MEP"]
    assert cyp == pytest.approx([148.3823] * 42, abs=1e-4)
    assert mep == pytest.approx([-158.3987] * 42, abs=1e-4)
    assert summaries["by_class"]["CYP"]["mean_trans_deviation_degrees"] == pytest.approx(31.6177, abs=1e-4)
    assert summaries["by_class"]["MEP"]["mean_trans_deviation_degrees"] == pytest.approx(21.6013, abs=1e-4)


def test_complete_interrepeat_enumeration_has_no_terminal_wraparound(accepted_seed_geometry):
    by_strand = {letter: [] for letter in "ABCDEF"}
    for seam in accepted_seed_geometry["seams"]:
        by_strand[seam["strand"]].append(
            (seam["source_repeat_index"], seam["destination_repeat_index"])
        )
    expected = [(index, index + 1) for index in range(1, 15)]
    assert all(pairs == expected for pairs in by_strand.values())


def test_rigid_hexaplex_strand_rotations_leave_dihedrals_invariant(accepted_seed_geometry):
    for strand_group in (("A", "C", "E"), ("B", "D", "F")):
        reference = [
            seam["periodic_omega"]["signed_degrees"]
            for seam in accepted_seed_geometry["seams"] if seam["strand"] == strand_group[0]
        ]
        for strand in strand_group[1:]:
            observed = [
                seam["periodic_omega"]["signed_degrees"]
                for seam in accepted_seed_geometry["seams"] if seam["strand"] == strand
            ]
            assert observed == pytest.approx(reference, abs=1e-10)


def test_wrapped_trans_deviation_near_both_trans_representations():
    assert ledger.trans_deviation_degrees(179.9) == pytest.approx(0.1)
    assert ledger.trans_deviation_degrees(-179.9) == pytest.approx(0.1)
    assert ledger.trans_deviation_degrees(180.1) == pytest.approx(0.1)
    assert ledger.trans_deviation_degrees(-180.1) == pytest.approx(0.1)


def test_circular_signed_mean_handles_wrap_boundary_and_matches_summary(accepted_seed_geometry):
    mean = ledger.circular_mean_degrees([179.0, -179.0])
    assert abs(abs(mean) - 180.0) < 1e-12
    values = [s["periodic_omega"]["signed_degrees"] for s in accepted_seed_geometry["seams"]]
    reported = accepted_seed_geometry["summaries"]["overall"]["mean_signed_omega_degrees_circular"]
    assert reported == pytest.approx(ledger.circular_mean_degrees(values), abs=1e-12)
    assert not math.isclose(reported, sum(values) / len(values), abs_tol=1.0)


def test_diagnostic_disabled_preserves_prior_deterministic_shape():
    result = bind.evaluate_two_class(
        *evaluator_inputs(), CANDIDATE_360_VECTOR, MEP_SEED
    )
    assert "periodic_seam_geometry" not in result


def test_monte_carlo_disabled_output_and_rng_trace_are_unchanged():
    runtime, backbone, bases, helical = evaluator_inputs()
    runtime.max_distance = 0.8
    runtime.num_steps = 5
    runtime.seed = 9
    runtime.num_candidates = 3
    runtime.monte_carlo_temperature = 300.0
    baseline = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, CANDIDATE_360_VECTOR, MEP_SEED
    )
    explicit_disabled = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, CANDIDATE_360_VECTOR, MEP_SEED,
        "", False, False, False, False, False,
    )
    for result in (baseline, explicit_disabled):
        assert "periodic_seam_geometry" not in result["initial_evaluation"]
    baseline.pop("runtime_seconds")
    explicit_disabled.pop("runtime_seconds")
    assert json.dumps(baseline, sort_keys=True) == json.dumps(explicit_disabled, sort_keys=True)


def test_explicit_monte_carlo_ledger_capture_marks_complete_geometry():
    runtime, backbone, bases, helical = evaluator_inputs()
    runtime.max_distance = 0.8
    runtime.num_steps = 0
    runtime.seed = 9
    runtime.num_candidates = 3
    runtime.monte_carlo_temperature = 300.0
    result = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, CANDIDATE_360_VECTOR, MEP_SEED,
        "", True, False, True,
    )
    captured = result["ledger_candidates"]
    assert len(captured) == 1
    assert captured[0]["periodic_seam_geometry_evaluated"] is True
    assert captured[0]["periodic_seam_geometry"]["seam_count"] == 84


def test_legacy_ledger_without_optional_geometry_remains_valid():
    from tests.test_two_class_candidate_ledger import _record

    old_record = _record()
    assert "periodic_seam_geometry" not in old_record
    ledger.validate_record(old_record)
