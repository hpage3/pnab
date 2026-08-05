"""Focused tests for the opt-in CYP/MEP eight-component Monte Carlo path."""

import hashlib
import json
import os
import platform

import pytest

from pnab import bind

from tests.test_two_class_evaluator import CANDIDATE_360_VECTOR, evaluator_inputs


CYP_SEED = CANDIDATE_360_VECTOR
MEP_SEED = [-179.911, 141.975, -139.382, 60.0996]


def _runtime(steps=25, seed=9):
    runtime, backbone, bases, helical = evaluator_inputs()
    runtime.max_distance = 0.8
    runtime.num_steps = steps
    runtime.seed = seed
    runtime.num_candidates = 3
    runtime.monte_carlo_temperature = 300.0
    return runtime, backbone, bases, helical


def _search(steps=25, seed=9, cyp=CYP_SEED, mep=MEP_SEED):
    return bind.run_two_class_monte_carlo(*_runtime(steps, seed), cyp, mep)


@pytest.fixture(scope="module")
def short_search():
    return _search()


def _class_pair(trace):
    return tuple(label.split(":", 1)[0] for label in trace["changed_components"])


def test_independent_state_and_all_proposal_class_combinations(short_search):
    assert short_search["component_labels"] == [
        "CYP:1", "CYP:2", "CYP:3", "CYP:4",
        "MEP:1", "MEP:2", "MEP:3", "MEP:4",
    ]
    trace = short_search["proposal_trace"]
    combinations = {_class_pair(item) for item in trace}
    assert any(pair == ("CYP", "CYP") for pair in combinations)
    assert any(pair == ("MEP", "MEP") for pair in combinations)
    assert any(set(pair) == {"CYP", "MEP"} for pair in combinations)

    retained = {"CYP": list(CYP_SEED), "MEP": list(MEP_SEED)}
    saw_cyp_only = saw_mep_only = saw_both = False
    for item in trace:
        classes = set(_class_pair(item))
        requested = item["requested_angles_degrees"]
        if classes == {"CYP"}:
            assert requested["MEP"] == pytest.approx(retained["MEP"])
            saw_cyp_only = True
        elif classes == {"MEP"}:
            assert requested["CYP"] == pytest.approx(retained["CYP"])
            saw_mep_only = True
        else:
            saw_both = True
        if item["transition_accepted"]:
            retained = {"CYP": list(requested["CYP"]), "MEP": list(requested["MEP"])}
    assert saw_cyp_only and saw_mep_only and saw_both


def test_exact_full_state_rollback_and_proposal_accounting(short_search):
    rollbacks = short_search["rollback_counts"]
    assert rollbacks["transitions"] > 0
    assert rollbacks["CYP_coordinate_buffer"] == rollbacks["transitions"]
    assert rollbacks["MEP_coordinate_buffer"] == rollbacks["transitions"]
    assert rollbacks["exact"] == rollbacks["transitions"]
    assert all(item["rollback_exact"] for item in short_search["proposal_trace"]
               if item["rollback"])
    counts = short_search["proposal_counts_by_class_and_rotor"]
    assert sum(counts["CYP"]) + sum(counts["MEP"]) == 2 * short_search["proposals"]


def test_maximum_closure_objective(short_search):
    for item in short_search["proposal_trace"]:
        closures = item["closure_distances_angstrom"]
        assert item["maximum_closure_objective_angstrom"] == pytest.approx(
            max(closures["CYP"], closures["MEP"]), abs=1e-12)


def test_both_closure_gate_precedes_energy_acceptance():
    result = _search(steps=0, cyp=CYP_SEED, mep=CYP_SEED)
    closures = result["initial_evaluation"]["closure_distances_angstrom"]
    assert closures["CYP"] < 0.8 < closures["MEP"]
    assert result["initial_accepted"] is False
    assert result["initial_first_failure_stage"] == "MEP_closure"


@pytest.mark.parametrize(
    "cyp,mep,max_distance,energy_filter,expected_stage",
    [
        (CYP_SEED, MEP_SEED, 0.8, [0.5, 3.0, 6.0, 100.0, 1000.0], "CYP_bond"),
        (CYP_SEED, CYP_SEED, 100.0, [1.0, 3.0, 6.0, 100.0, 1000.0], "MEP_bond"),
        (CYP_SEED, MEP_SEED, 0.8, [1.0, 2.4, 6.0, 100.0, 1000.0], "CYP_angle"),
        (CYP_SEED, CYP_SEED, 100.0, [float("inf"), 3.0, 6.0, 100.0, 1000.0], "MEP_angle"),
    ],
)
def test_class_specific_seam_gates(cyp, mep, max_distance, energy_filter, expected_stage):
    runtime, backbone, bases, helical = _runtime(steps=0)
    runtime.max_distance = max_distance
    runtime.energy_filter = energy_filter
    result = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, cyp, mep)
    assert result["initial_first_failure_stage"] == expected_stage


def test_fixed_seed_is_deterministically_reproducible(short_search):
    repeated = _search()
    for key in (
        "proposals", "proposal_counts_by_class_and_rotor", "rollback_counts",
        "first_failure_distribution", "accepted_candidates",
    ):
        assert repeated[key] == short_search[key]
    assert json.dumps(repeated["proposal_trace"], sort_keys=True) == json.dumps(
        short_search["proposal_trace"], sort_keys=True)


def test_fixed_seed_energy_rejection_trace_matches_preoptimization_bytes():
    system = platform.system()
    if system == "Linux":
        expected_proposal_counts = {
            "CYP": [250, 250, 279, 250],
            "MEP": [247, 241, 245, 238],
        }
        expected_rollback_counts = {
            "transitions": 980,
            "CYP_coordinate_buffer": 980,
            "MEP_coordinate_buffer": 980,
            "exact": 980,
        }
        expected_first_failures = {
            "distance_transition": 980,
            "CYP_closure": 14,
            "MEP_closure": 2,
            "CYP_bond": 4,
        }
        expected_trace_sha256 = (
            "6c9f35152c3efc40f0d1351dd4533e308b9776e7434b676d818b8e7103a65ead"
        )
    elif system == "Windows":
        expected_proposal_counts = {
            "CYP": [262, 237, 237, 238],
            "MEP": [254, 248, 250, 274],
        }
        expected_rollback_counts = {
            "transitions": 973,
            "CYP_coordinate_buffer": 973,
            "MEP_coordinate_buffer": 973,
            "exact": 973,
        }
        expected_first_failures = {
            "CYP_bond": 10,
            "CYP_closure": 10,
            "MEP_angle": 1,
            "MEP_bond": 2,
            "MEP_closure": 4,
            "distance_transition": 973,
        }
        expected_trace_sha256 = (
            "84e5694ceb3a4f2005509d5d7aba8b6c6202408ffa54371bc6603d301cdfc122"
        )
    else:
        pytest.skip(
            "No confirmed pre-optimization trace baseline for {}".format(system)
        )

    result = _search(steps=1000)
    assert result["proposal_counts_by_class_and_rotor"] == expected_proposal_counts
    assert result["rollback_counts"] == expected_rollback_counts
    assert result["first_failure_distribution"] == expected_first_failures
    assert result["accepted_candidates"] == []
    trace_bytes = json.dumps(result["proposal_trace"], sort_keys=True).encode()
    assert hashlib.sha256(trace_bytes).hexdigest() == expected_trace_sha256


def test_legacy_monte_carlo_output_is_unchanged(tmp_path):
    runtime, backbone, bases, helical = _runtime(steps=100, seed=0)
    runtime.search_algorithm = "monte carlo search"
    runtime.diagnostics = False
    runtime.diagnostics_trace = False
    previous = os.getcwd()
    try:
        os.chdir(str(tmp_path))
        output = bind.run(runtime, backbone, bases, helical, "candidate", False)
    finally:
        os.chdir(previous)
    assert hashlib.sha256(output.encode()).hexdigest() == (
        "f7296db5055b8d4be68192884dc6afc837df8669314f2e92a8804c494a9b8c34"
    )
    assert not list(tmp_path.glob("candidate_*.pdb"))
