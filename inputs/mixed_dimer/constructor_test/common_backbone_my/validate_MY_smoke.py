"""Validate options_MY_smoke.yaml without invoking pNAB run/search methods."""

from __future__ import annotations

import copy
import json
import os
from pathlib import Path

import yaml

import diagnose_constructor as diagnostic
from openbabel import openbabel as ob
from pnab import bind
from pnab.driver import options as option_schema


HERE = Path(__file__).resolve().parent
YAML_PATH = HERE / "options_MY_smoke.yaml"
BACKBONE_ROLES = {
    1: "N2", 4: "C3", 6: "C4(vector)", 7: "C1", 8: "O24", 9: "N9",
    11: "C10", 13: "C11", 17: "C7", 18: "O8", 19: "N26",
}
BASE_ROLES = {
    "M": {1: "C3(vector)", 2: "C4", 5: "C5", 8: "N6", 10: "C16", 11: "N17",
          12: "C18", 13: "N19", 14: "C20", 15: "N21", 16: "N22", 19: "N23"},
    "Y": {1: "C27(vector)", 2: "C28", 5: "C29", 8: "N30", 9: "C37", 10: "N38",
          12: "C39", 13: "N40", 15: "C41", 16: "O42", 17: "O43", 18: "O44"},
}


def atom_name(mol: ob.OBMol, index: int) -> str:
    atom = mol.GetAtom(index)
    residue = atom.GetResidue()
    return residue.GetAtomID(atom).strip() if residue else f"#{index}"


def assembled_roles(label: str, base_atoms_before_deletion: int) -> dict[int, str]:
    roles = {}
    for old_index, name in BASE_ROLES[label].items():
        if old_index != diagnostic.BASE_LINKER[1]:
            roles[old_index - 1 if old_index > diagnostic.BASE_LINKER[1] else old_index] = f"{label}_base:{name}"
    base_atoms_after_deletion = base_atoms_before_deletion - 1
    for old_index, name in BACKBONE_ROLES.items():
        if old_index != diagnostic.BB_LINKER[1]:
            shifted = old_index - 1 if old_index > diagnostic.BB_LINKER[1] else old_index
            roles[base_atoms_after_deletion + shifted] = f"backbone:{name}"
    return roles


def mapped_fixed_bonds(base_atom_count_before_deletion: int, fixed_bonds, bb_vector: int):
    """Mirror Containers.cpp:508-524 for this non-linker fixed bond."""
    base_atoms_after_vector_deletion = base_atom_count_before_deletion - 1
    mapped = []
    for pair in fixed_bonds:
        adjusted = []
        for index in pair:
            if index == bb_vector:
                raise RuntimeError("this smoke validator does not expect a fixed bond on the deleted linker")
            if index < bb_vector:
                adjusted.append(index + base_atoms_after_vector_deletion)
            else:
                adjusted.append(index - 1 + base_atoms_after_vector_deletion)
        mapped.append(adjusted)
    return mapped


def enumerate_rotors(unit: diagnostic.Unit, base_atoms_before_deletion: int, fixed_local):
    mol = unit.mol
    base_stop = base_atoms_before_deletion - 1
    fixed_assembled = mapped_fixed_bonds(
        base_atoms_before_deletion, fixed_local, diagnostic.BB_LINKER[1]
    )
    roles = assembled_roles(unit.label, base_atoms_before_deletion)

    def role(index: int) -> str:
        return roles.get(index, atom_name(mol, index))

    fix_atoms = ob.OBBitVec(mol.NumAtoms())
    for index in range(1, base_stop + 1):
        fix_atoms.SetBitOn(index)
    rotor_list = ob.OBRotorList()
    if not rotor_list.Setup(mol):
        raise RuntimeError(f"OBRotorList setup failed for {unit.label}")
    rotor_list.SetFixAtoms(fix_atoms)
    rotor_list.SetRotAtomsByFix(mol)

    raw = []
    retained = []
    excluded_fixed = []
    excluded_base = []
    # The Windows SWIG module exposes the underlying vector iterator via
    # BeginRotors(), but does not wrap the C++ OBRotorIterator typedef.
    iterator = rotor_list.BeginRotors()
    rotor = rotor_list.BeginRotor(iterator)
    while rotor:
        quartet = list(rotor.GetDihedralAtoms())
        central = [quartet[1], quartet[2]]
        item = {
            "quartet_indices": quartet,
            "quartet_names": [role(index) for index in quartet],
            "central_indices": central,
            "central_names": [role(index) for index in central],
        }
        raw.append(item)
        if any(set(central) == set(pair) for pair in fixed_assembled):
            excluded_fixed.append(item)
        elif central[0] < base_stop and central[1] < base_stop:
            excluded_base.append(item)
        else:
            retained.append(item)
        rotor = rotor_list.NextRotor(iterator)
    # SWIG exposes no destructor for this typedef; relinquishing wrapper ownership
    # avoids a false-positive leak warning at interpreter shutdown.
    iterator.disown()

    return {
        "raw_rotors": raw,
        "fixed_bonds_assembled": [
            {
                "indices": pair,
                "names": [role(index) for index in pair],
            }
            for pair in fixed_assembled
        ],
        "excluded_fixed": excluded_fixed,
        "excluded_base_internal": excluded_base,
        "pnab_search_rotors": retained,
    }


def construct_option_containers(validated):
    backbone = bind.Backbone()
    backbone.file_path = str((HERE / validated["Backbone"]["file_path"]).resolve())
    backbone.interconnects = validated["Backbone"]["interconnects"]
    backbone.linker = validated["Backbone"]["linker"]
    backbone.fixed_bonds = validated["Backbone"]["fixed_bonds"]

    bases = []
    for key in ("Base 1", "Base 2"):
        source = validated[key]
        base = bind.Base()
        base.file_path = str((HERE / source["file_path"]).resolve())
        base.linker = source["linker"]
        base.code = source["code"]
        base.name = source["name"]
        base.pair_name = source["pair_name"]
        bases.append(base)
    return backbone, bases


def main() -> int:
    raw = yaml.load(YAML_PATH.read_text(), Loader=yaml.FullLoader)
    validated = copy.deepcopy(raw)
    previous = Path.cwd()
    try:
        os.chdir(HERE)
        option_schema.validate_all_options(validated)
    finally:
        os.chdir(previous)

    expected = {
        "interconnects": [19, 1],
        "linker": [4, 6],
        "fixed_bonds": [[7, 9]],
    }
    for key, value in expected.items():
        if validated["Backbone"][key] != value:
            raise RuntimeError(f"Backbone.{key} changed during validation")
    if validated["RuntimeParameters"]["strand"] != ["M", "Y"]:
        raise RuntimeError("strand did not validate to ['M', 'Y']")
    if validated["RuntimeParameters"]["build_strand"] != [True, False, False, False, False, False]:
        raise RuntimeError("more than the primary strand would be built")
    if validated["RuntimeParameters"]["strand_orientation"][0] is not True:
        raise RuntimeError("primary strand orientation is not true")

    resolved_paths = {}
    for section in ("Backbone", "Base 1", "Base 2"):
        path = (HERE / validated[section]["file_path"]).resolve()
        resolved_paths[section] = {"path": str(path), "exists": path.is_file()}
        if not path.is_file():
            raise RuntimeError(f"missing input path: {path}")

    backbone_container, base_containers = construct_option_containers(validated)
    m_unit = diagnostic.construct_unit("M")
    y_unit = diagnostic.construct_unit("Y")
    m_rotors = enumerate_rotors(m_unit, 21, validated["Backbone"]["fixed_bonds"])
    y_rotors = enumerate_rotors(y_unit, 18, validated["Backbone"]["fixed_bonds"])

    complementary_requested = any(validated["RuntimeParameters"]["build_strand"][i] for i in (1, 3, 5))
    labels = {
        base.name: {
            "code": base.code,
            "pair_name": base.pair_name,
            "file": base.file_path,
        }
        for base in base_containers
    }
    result = {
        "yaml": str(YAML_PATH),
        "option_validation": "passed",
        "resolved_paths": resolved_paths,
        "indices": {
            "Backbone.interconnects": backbone_container.interconnects,
            "Backbone.linker": backbone_container.linker,
            "M_base.linker": base_containers[0].linker,
            "Y_base.linker": base_containers[1].linker,
            "Backbone.fixed_bonds": backbone_container.fixed_bonds,
        },
        "labels": labels,
        "complementary_strand_requested": complementary_requested,
        "runtime_metadata": {
            "strand": validated["RuntimeParameters"]["strand"],
            "build_strand": validated["RuntimeParameters"]["build_strand"],
            "strand_orientation": validated["RuntimeParameters"]["strand_orientation"],
            "is_helical": validated["HelicalParameters"]["is_helical"],
            "h_rise": validated["HelicalParameters"]["h_rise"],
            "h_twist": validated["HelicalParameters"]["h_twist"],
            "phase_verified": "M then Y in chemical N-to-C order",
        },
        "assemblies": {
            "M": {
                "atoms": m_unit.mol.NumAtoms(),
                "bonds": m_unit.mol.NumBonds(),
                "attachment": m_unit.report["attachment"],
                "checks": m_unit.report["checks"],
            },
            "Y": {
                "atoms": y_unit.mol.NumAtoms(),
                "bonds": y_unit.mol.NumBonds(),
                "attachment": y_unit.report["attachment"],
                "checks": y_unit.report["checks"],
            },
        },
        "rotors": {"M": m_rotors, "Y": y_rotors},
        "methods_not_called": ["pnab.bind.run", "pNAB.run", "ConformationSearch.run"],
    }
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
