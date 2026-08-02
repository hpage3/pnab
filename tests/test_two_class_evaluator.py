"""Focused tests for the opt-in deterministic CYP/MEP evaluator."""

from pathlib import Path

import pytest

from pnab import bind


ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "inputs" / "hexaplex" / "ala" / "pilot" / "left_parallel"
CANDIDATE_360_VECTOR = [12.349683, 163.892415, -140.883927, -161.269362]


def evaluator_inputs(mep_path=None):
    backbone = bind.Backbone()
    backbone.file_path = str(PILOT / "backbone.pdb")
    backbone.interconnects = [15, 2]
    backbone.linker = [1, 4]
    backbone.fixed_bonds = [[5, 8]]

    cyp = bind.Base()
    cyp.name = "Y"
    cyp.code = "CYP"
    cyp.file_path = str(PILOT / "CYP_sidechain_aligned.pdb")
    cyp.linker = [2, 1]
    cyp.pair_name = "M"

    mep = bind.Base()
    mep.name = "M"
    mep.code = "MEP"
    mep.file_path = str(mep_path or PILOT / "MEP_sidechain_aligned.pdb")
    mep.linker = [2, 1]
    mep.pair_name = "Y"

    helical = bind.HelicalParameters()
    helical.h_rise = 3.4
    helical.h_twist = -30.0
    helical.is_helical = True

    runtime = bind.RuntimeParameters()
    runtime.strand = ["Y"] * 15
    runtime.build_strand = [True] * 6
    runtime.strand_orientation = [True] * 6
    runtime.is_hexad = True
    runtime.ff_type = "MMFF94"
    runtime.energy_filter = [1.0, 3.0, 6.0, 100.0, 1000.0]
    return runtime, backbone, [cyp, mep], helical


@pytest.fixture(scope="module")
def candidate_evaluation():
    args = evaluator_inputs()
    return bind.evaluate_two_class(
        *args, CANDIDATE_360_VECTOR, CANDIDATE_360_VECTOR
    )


def test_rotor_schema_correspondence_and_closures(candidate_evaluation):
    result = candidate_evaluation
    assert result["rotor_schemas_correspond"] is True
    cyp = result["rotor_schemas"]["CYP"]
    mep = result["rotor_schemas"]["MEP"]
    assert len(cyp) == len(mep) == 4
    expected_quartets = [
        ["CC", "CB", "CA", "C"],
        ["N", "CA", "C", "N'"],
        ["C", "N'", "CA'", "C'"],
        ["CB'", "CA'", "C'", "O'"],
    ]
    assert [entry["quartet_roles"] for entry in cyp] == expected_quartets
    assert [entry["quartet_roles"] for entry in mep] == expected_quartets
    assert [entry["bond_order"] for entry in cyp] == [1, 1, 1, 1]
    assert [entry["bond_order"] for entry in mep] == [1, 1, 1, 1]
    assert [entry["rotating_atom_name_mask"] for entry in cyp] == [
        entry["rotating_atom_name_mask"] for entry in mep
    ]

    closures = result["closure_distances_angstrom"]
    assert closures["CYP"] == pytest.approx(0.29016622, abs=2e-6)
    assert closures["MEP"] == pytest.approx(13.60691216, abs=2e-6)
    assert result["measured_angles_degrees"]["CYP"] == pytest.approx(
        CANDIDATE_360_VECTOR, abs=0.02
    )
    assert result["measured_angles_degrees"]["MEP"] == pytest.approx(
        CANDIDATE_360_VECTOR, abs=0.02
    )


def test_independent_buffers_and_c3_class_assignment(candidate_evaluation):
    result = candidate_evaluation
    assert result["coordinate_buffers_distinct"] is True
    assert result["base_unit_atom_counts"] == {"CYP": 32, "MEP": 35}
    assert result["strand_coordinate_classes"] == [
        "CYP", "MEP", "CYP", "MEP", "CYP", "MEP"
    ]
    counts = result["strand_atom_counts"]
    assert counts[0] == counts[2] == counts[4]
    assert counts[1] == counts[3] == counts[5]
    assert counts[0] != counts[1]

    probes = result["strand_backbone_probe_coordinates"]
    assert probes[0][2] == pytest.approx(probes[2][2], abs=1e-10)
    assert probes[0][2] == pytest.approx(probes[4][2], abs=1e-10)
    assert probes[1][2] == pytest.approx(probes[3][2], abs=1e-10)
    assert probes[1][2] == pytest.approx(probes[5][2], abs=1e-10)
    assert probes[0][2] != pytest.approx(probes[1][2], abs=1e-4)


def test_separate_seam_and_whole_system_metrics(candidate_evaluation):
    result = candidate_evaluation
    availability = result["metric_availability"]
    assert all(availability.values())
    assert result["failure_stage"] == "none"
    seam = result["class_seam_energies"]
    assert seam["CYP_bond_kcal_per_mol"] == pytest.approx(0.73592617, abs=2e-5)
    assert seam["CYP_angle_kcal_per_mol"] == pytest.approx(2.50696820, abs=2e-5)
    assert seam["MEP_bond_kcal_per_mol"] > 1e6
    assert seam["MEP_angle_kcal_per_mol"] > 3.0
    assert seam["maximum_class_bond_kcal_per_mol"] == seam["MEP_bond_kcal_per_mol"]
    assert seam["maximum_class_angle_kcal_per_mol"] == seam["MEP_angle_kcal_per_mol"]
    whole = result["whole_system_energies"]
    assert all(key in whole for key in (
        "torsion_kcal_per_mol_per_nucleotide",
        "vdw_kcal_per_mol_per_nucleotide",
        "total_kcal_per_mol_per_nucleotide",
    ))
    assert result["torsion_constraints_validity"].startswith("valid:")


def test_legacy_shared_coordinate_regression(candidate_evaluation):
    legacy = candidate_evaluation["legacy_shared_coordinate_reference"]
    assert legacy["accepted_with_unbounded_filters"] is True
    assert legacy["failure_stage"] == "none"
    assert legacy["combined_atom_count"] == 2847
    # These are candidate_360's pre-change in-memory values. Tolerances cover
    # the committed six-decimal angle vector used by this deterministic test.
    assert legacy["bond_kcal_per_mol"] == pytest.approx(0.729765, abs=0.01)
    assert legacy["angle_kcal_per_mol"] == pytest.approx(2.503451, abs=0.01)
    assert legacy["torsion_kcal_per_mol_per_nucleotide"] == pytest.approx(5.710152, abs=0.002)
    assert legacy["vdw_kcal_per_mol_per_nucleotide"] == pytest.approx(62.722146, abs=0.01)
    assert legacy["total_kcal_per_mol_per_nucleotide"] == pytest.approx(-139.474205, abs=0.02)


def test_mismatched_schema_is_rejected(tmp_path):
    source = (PILOT / "MEP_sidechain_aligned.pdb").read_text()
    mismatched = source.replace("ATOM      3  CC ", "ATOM      3  ZZ ", 1)
    path = tmp_path / "MEP_mismatched.pdb"
    path.write_text(mismatched)
    args = evaluator_inputs(path)
    with pytest.raises(RuntimeError, match="rotor schema mismatch.*quartet roles"):
        bind.evaluate_two_class(*args, CANDIDATE_360_VECTOR, CANDIDATE_360_VECTOR)


def test_vector_length_is_validated():
    args = evaluator_inputs()
    with pytest.raises(RuntimeError, match="CYP angle vector has 3 values; expected 4"):
        bind.evaluate_two_class(*args, CANDIDATE_360_VECTOR[:3], CANDIDATE_360_VECTOR)
