"""Focused tests for opt-in pre-assembly endpoint-orientation geometry."""

import json
import math

import pytest

import two_class_candidate_ledger as ledger
from pnab import bind
from tests.test_two_class_evaluator import CANDIDATE_360_VECTOR, evaluator_inputs
from tests.test_two_class_monte_carlo import MEP_SEED


@pytest.fixture(scope="module")
def orientation_result():
    return bind.evaluate_two_class(
        *evaluator_inputs(), CANDIDATE_360_VECTOR, MEP_SEED, False, True
    )


def _matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _transpose(a):
    return [list(row) for row in zip(*a)]


def _quaternion_matrix(q):
    w, x, y, z = q
    return [
        [1 - 2*y*y - 2*z*z, 2*x*y - 2*z*w, 2*x*z + 2*y*w],
        [2*x*y + 2*z*w, 1 - 2*x*x - 2*z*z, 2*y*z - 2*x*w],
        [2*x*z - 2*y*w, 2*y*z + 2*x*w, 1 - 2*x*x - 2*y*y],
    ]


def test_exact_runtime_atom_roles_and_class_specific_indices(orientation_result):
    classes = orientation_result["endpoint_orientation_geometry"]["class_results"]
    expected = {
        "CYP": {"retained_N_double_prime": 31, "retained_C_prime": 29,
                "retained_H_double_prime": 32, "retained_CA_prime": 26,
                "retained_O_prime": 30, "duplicate_N": 19, "duplicate_CA": 18,
                "duplicate_H1": 20, "duplicate_C": 21},
        "MEP": {"retained_N_double_prime": 34, "retained_C_prime": 32,
                "retained_H_double_prime": 35, "retained_CA_prime": 29,
                "retained_O_prime": 33, "duplicate_N": 22, "duplicate_CA": 21,
                "duplicate_H1": 23, "duplicate_C": 24},
    }
    for class_name, values in classes.items():
        mapping = {item["atom_role"]: item for item in values["atom_mapping"]}
        assert {role: mapping[role]["base_unit_runtime_index"] for role in expected[class_name]} == expected[class_name]
        assert all(mapping[role]["confidence_level"] == "high" for role in expected[class_name])
        assert mapping["duplicate_N"]["assembled_chain_runtime_index"] is None
        assert mapping["duplicate_CA"]["assembled_chain_runtime_index"] is not None


def test_coordinate_state_and_accepted_seed_audit_values(orientation_result):
    geometry = orientation_result["endpoint_orientation_geometry"]
    assert geometry["schema_version"] == "endpoint_orientation_geometry_v1"
    assert geometry["coordinate_state"]["label"] == "pre_assembly_endpoint_geometry"
    cyp, mep = geometry["class_results"]["CYP"], geometry["class_results"]["MEP"]
    assert cyp["positional_closure"]["distance_angstrom"] == pytest.approx(0.290166220, abs=2e-9)
    assert mep["positional_closure"]["distance_angstrom"] == pytest.approx(0.225352400, abs=2e-9)
    assert cyp["tangent"]["unsigned_angle_degrees"] == pytest.approx(123.8031, abs=1e-4)
    assert mep["tangent"]["unsigned_angle_degrees"] == pytest.approx(111.7132, abs=1e-4)
    assert cyp["nh_direction"]["unsigned_angle_degrees"] == pytest.approx(82.8838, abs=1e-4)
    assert mep["nh_direction"]["unsigned_angle_degrees"] == pytest.approx(53.1823, abs=1e-4)
    assert cyp["plane_normals"]["orientation_insensitive_angle_degrees"] == pytest.approx(86.6386, abs=1e-4)
    assert mep["plane_normals"]["orientation_insensitive_angle_degrees"] == pytest.approx(53.9689, abs=1e-4)


def test_frames_rotations_quaternions_and_axis_angles(orientation_result):
    for value in orientation_result["endpoint_orientation_geometry"]["class_results"].values():
        frames = value["endpoint_frames"]
        assert frames["available"] is True
        for name in ("retained_frame", "duplicate_side_frame"):
            identity = _matmul(frames[name], _transpose(frames[name]))
            for i in range(3):
                for j in range(3):
                    assert identity[i][j] == pytest.approx(1.0 if i == j else 0.0, abs=2e-12)
        assert frames["relative_rotation_determinant"] == pytest.approx(1.0, abs=2e-12)
        quaternion_matrix = _quaternion_matrix(frames["quaternion_wxyz"])
        for observed, expected in zip(sum(quaternion_matrix, []), sum(frames["relative_rotation_matrix"], [])):
            assert observed == pytest.approx(expected, abs=2e-12)
        q_angle = 2 * math.degrees(math.acos(min(1.0, abs(frames["quaternion_wxyz"][0]))))
        assert q_angle == pytest.approx(frames["axis_angle"]["angle_degrees"], abs=2e-12)


def test_rigid_strand_and_repeat_invariance(orientation_result):
    for value in orientation_result["endpoint_orientation_geometry"]["class_results"].values():
        checks = value["invariance_checks"]
        assert checks["maximum_rigid_60_degree_rotation_scalar_variation_degrees"] < 1e-12
        assert checks["maximum_repeated_seam_scalar_variation_degrees"] < 1e-12


def test_hydrogen_unavailable_is_null_with_reason(tmp_path):
    source = (evaluator_inputs()[1].file_path)
    text = open(source, encoding="utf-8").read().replace(" H1 ", " Q1 ", 1)
    path = tmp_path / "backbone_without_named_h1.pdb"
    path.write_text(text)
    runtime, backbone, bases, helical = evaluator_inputs()
    backbone.file_path = str(path)
    result = bind.evaluate_two_class(runtime, backbone, bases, helical,
                                     CANDIDATE_360_VECTOR, MEP_SEED, False, True)
    for value in result["endpoint_orientation_geometry"]["class_results"].values():
        assert value["nh_direction"]["available"] is False
        assert value["nh_direction"]["unsigned_angle_degrees"] is None
        assert value["nh_direction"]["reason"]
        assert value["plane_normals"]["available"] is False


def test_disabled_deterministic_output_shape_is_unchanged():
    args = evaluator_inputs()
    implicit = bind.evaluate_two_class(*args, CANDIDATE_360_VECTOR, MEP_SEED)
    explicit = bind.evaluate_two_class(*args, CANDIDATE_360_VECTOR, MEP_SEED, False, False)
    assert "endpoint_orientation_geometry" not in implicit
    assert json.dumps(implicit, sort_keys=True) == json.dumps(explicit, sort_keys=True)


def test_old_ledger_and_optional_orientation_are_backward_compatible():
    from tests.test_two_class_candidate_ledger import _record
    old = _record()
    ledger.validate_record(old)
    enriched = dict(old, endpoint_orientation_geometry={"evaluated": False, "value": None})
    ledger.validate_record(enriched)


def test_monte_carlo_ledger_capture_is_explicit_and_stage_bounded():
    runtime, backbone, bases, helical = evaluator_inputs()
    runtime.max_distance = 0.8
    runtime.num_steps = 0
    runtime.monte_carlo_temperature = 300.0
    result = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, CANDIDATE_360_VECTOR, MEP_SEED,
        "", True, False, False, False, True,
    )
    assert result["initial_evaluation"]["endpoint_orientation_geometry"]["evaluated"] is True
    assert len(result["ledger_candidates"]) == 1
    captured = result["ledger_candidates"][0]
    assert captured["endpoint_orientation_geometry_evaluated"] is True
    assert captured["endpoint_orientation_geometry"]["schema_version"] == "endpoint_orientation_geometry_v1"
