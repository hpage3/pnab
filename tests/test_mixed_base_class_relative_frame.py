"""Regression tests for class-relative mixed-base assembly."""

import json
import os
from pathlib import Path

import pytest

from pnab import bind


ROOT = Path(__file__).resolve().parents[1]
MIXED = ROOT / "runs" / "mixed_dimer" / "diagnostic_MY_340_32_gate110"


def _rotated_y(source, destination):
    lines = []
    for line in source.read_text().splitlines(True):
        if line.startswith(("ATOM  ", "HETATM")):
            x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            # Proper 90-degree z rotation followed by an arbitrary translation.
            x, y, z = -y + 17.0, x - 11.0, z + 4.5
            line = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
        lines.append(line)
    destination.write_text("".join(lines))


def _model(y_path, diagnostics_file, reproduction=False):
    backbone = bind.Backbone()
    backbone.file_path = str(MIXED / "common_backbone.pdb")
    backbone.interconnects = [19, 1]
    backbone.linker = [4, 6]
    backbone.fixed_bonds = [[7, 9]]

    mep = bind.Base()
    mep.name, mep.code, mep.pair_name = "M", "MEP", "Y"
    mep.file_path, mep.linker = str(MIXED / "M_base.pdb"), [2, 1]
    cyp = bind.Base()
    cyp.name, cyp.code, cyp.pair_name = "Y", "CYP", "M"
    cyp.file_path, cyp.linker = str(y_path), [2, 1]

    helical = bind.HelicalParameters()
    helical.is_helical, helical.h_rise, helical.h_twist = True, 3.4, 32.0

    runtime = bind.RuntimeParameters()
    runtime.strand = ["M", "Y"]
    runtime.build_strand = [True, False, False, False, False, False]
    runtime.strand_orientation = [True, False, False, False, False, False]
    runtime.is_hexad = False
    runtime.ff_type = "MMFF94"
    runtime.search_algorithm = "random search"
    runtime.num_steps, runtime.num_candidates, runtime.seed = (
        100000 if reproduction else 1), 3, 0
    runtime.max_distance = 1.1 if reproduction else 100.0
    runtime.energy_filter = ([1.0, 3.0, 6.0, 100.0, 1000.0]
                             if reproduction else [1.0e9] * 5)
    runtime.diagnostics = True
    runtime.diagnostics_trace = True
    runtime.diagnostics_file = str(diagnostics_file)
    return runtime, backbone, [mep, cyp], helical


def _run(directory, y_path, reproduction=False):
    directory.mkdir()
    diagnostics_file = directory / "diagnostics.json"
    previous = Path.cwd()
    try:
        os.chdir(str(directory))
        bind.run(*_model(y_path, diagnostics_file, reproduction), "candidate", False)
    finally:
        os.chdir(str(previous))
    return json.loads(diagnostics_file.read_text())


def _recognition_linker_term(summary):
    terms = [term for term in summary["angle_energy_terms"]["terms"]
             if term["involves_recognition_unit"]]
    assert len(terms) == 1
    return terms[0]


def test_mixed_base_frame_is_proper_and_source_like(tmp_path):
    summary = _run(tmp_path / "original", MIXED / "Y_base.pdb", reproduction=True)
    seam = summary["periodic_seam_orientation"]
    assert seam["available"] is True
    assert seam["relative_frame_determinant"] == pytest.approx(1.0, abs=1e-12)

    recognition = _recognition_linker_term(summary)
    matching = [item for item in seam["adjacent_angles"]
                if item["atom_indices"] == recognition["atom_indices"]]
    assert len(matching) == 1
    # Authoritative ANT 46 C27-C28 is 1.523 A; the constructed rigid placement
    # retains the pNAB-set 1.520 A linker length.
    assert matching[0]["outer_bond_length_angstrom"] == pytest.approx(1.520, abs=0.005)
    assert 100.0 < recognition["measured_angle_degrees"] < 125.0


def test_standalone_y_rigid_transform_does_not_change_assembly(tmp_path):
    transformed_y = tmp_path / "Y_rigidly_transformed.pdb"
    _rotated_y(MIXED / "Y_base.pdb", transformed_y)
    original = _run(tmp_path / "original", MIXED / "Y_base.pdb")
    transformed = _run(tmp_path / "transformed", transformed_y)

    original_trace, transformed_trace = original["proposal_trace"][0], transformed["proposal_trace"][0]
    for key in ("proposal_index", "torsions_radians", "changed_rotors", "operation",
                "closure_distance", "first_rejection_stage", "accepted"):
        if key in ("torsions_radians", "closure_distance"):
            assert transformed_trace[key] == pytest.approx(original_trace[key], abs=1e-14)
        else:
            assert transformed_trace[key] == original_trace[key]
    assert transformed_trace["energies"] == pytest.approx(original_trace["energies"], abs=2e-9)
    assert transformed["counters"] == original["counters"]
    assert transformed["minimum_observed_energies"] == pytest.approx(
        original["minimum_observed_energies"], abs=2e-9)
    assert _recognition_linker_term(transformed)["measured_angle_degrees"] == pytest.approx(
        _recognition_linker_term(original)["measured_angle_degrees"], abs=2e-9)
    transformed_seam = transformed["periodic_seam_orientation"]
    original_seam = original["periodic_seam_orientation"]
    for key in (
        "seam_bond_length_angstrom",
        "endpoint_bond_vector_mismatch_degrees",
        "linker_frame_rotation_mismatch_degrees",
        "plane_normal_mismatch_degrees",
        "relative_frame_determinant",
    ):
        assert transformed_seam[key] == pytest.approx(original_seam[key], abs=2e-9)
