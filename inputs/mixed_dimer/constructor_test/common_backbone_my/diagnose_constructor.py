"""Constructor-only topology diagnostic for the mixed MelDab/Glu-CyDab/Ala model.

This intentionally does not call pnab.bind.run or any search entry point.  The installed
binding does not expose PNAB::BaseUnit or PNAB::Chain, so the operations below mirror
Containers.cpp BaseUnit::BaseUnit and Chain.cpp Chain::setupChain with Open Babel from
the same conda environment.  No output structure is written.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from dataclasses import dataclass
from pathlib import Path

# Importing the compiled binding first initializes BABEL_LIBDIR/BABEL_DATADIR and
# loads Open Babel plugins on Windows.  No pnab run/search entry point is called.
os.environ.setdefault("CONDA_PREFIX", sys.prefix)
_babel_bin = Path(sys.prefix) / "Library" / "bin"
os.environ.setdefault("BABEL_LIBDIR", str(_babel_bin))
os.environ.setdefault("BABEL_DATADIR", str(Path(sys.prefix) / "share" / "openbabel"))
os.environ["PATH"] = str(_babel_bin) + os.pathsep + os.environ.get("PATH", "")
if hasattr(os, "add_dll_directory"):
    _babel_dll_directory = os.add_dll_directory(str(_babel_bin))
from pnab import bind as _pnab_bind  # noqa: F401
from openbabel import openbabel as ob

ob.OBPlugin.LoadAllPlugins()


SOURCE_SHA256 = "096DD900FD1719BC9A5C7AFB0A7A5092C3461141AE8A7D347539C136D3010C46"
HERE = Path(__file__).resolve().parent
BACKBONE = HERE / "common_backbone.pdb"
BASES = {"M": HERE / "M_base.pdb", "Y": HERE / "Y_base.pdb"}

# Fragment-local, one-based indices.
BB_LINKER = (4, 6)  # retained C3, sacrificial C4
BB_INTERCONNECTS = (1, 19)  # requested convention: retained N2, sacrificial N26
BASE_LINKER = (2, 1)  # retained arm carbon, sacrificial peptide-core carbon
FIXED_BONDS = ((7, 9),)  # internal C1-N9 peptide bond; C7-N26 is sacrificial
SOURCE_MAP = {
    BACKBONE: {1: 2, 2: 46, 3: 47, 4: 3, 5: 48, 6: 4, 7: 1, 8: 24, 9: 9, 10: 54,
               11: 10, 12: 55, 13: 11, 14: 56, 15: 57, 17: 7, 18: 8, 19: 26, 20: 65},
    BASES["M"]: {1: 3, 2: 4, 3: 49, 4: 50, 5: 5, 6: 51, 7: 52, 8: 6, 9: 53,
                  10: 16, 11: 17, 12: 18, 13: 19, 14: 20, 15: 21, 16: 22, 17: 61,
                  18: 62, 19: 23, 20: 63, 21: 64},
    BASES["Y"]: {1: 27, 2: 28, 3: 67, 4: 68, 5: 29, 6: 69, 7: 70, 8: 30,
                  9: 37, 10: 38, 11: 76, 12: 39, 13: 40, 14: 77, 15: 41, 16: 42,
                  17: 43, 18: 44},
}


def read_pdb(path: Path) -> ob.OBMol:
    conversion = ob.OBConversion()
    if not conversion.SetInFormat("pdb"):
        raise RuntimeError("Open Babel PDB reader is unavailable")
    mol = ob.OBMol()
    if not conversion.ReadFile(mol, str(path)):
        raise RuntimeError(f"Open Babel could not read {path}")
    return mol


def atom_name(atom: ob.OBAtom) -> str:
    residue = atom.GetResidue()
    return residue.GetAtomID(atom).strip() if residue is not None else f"#{atom.GetIdx()}"


def bond_count(mol: ob.OBMol) -> int:
    return mol.NumBonds()


def pdb_coordinates(path: Path) -> dict[int, tuple[float, float, float]]:
    coordinates = {}
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            coordinates[int(line[6:11])] = (
                float(line[30:38]), float(line[38:46]), float(line[46:54])
            )
    return coordinates


def coordinate_provenance(source_path: Path) -> dict:
    source = pdb_coordinates(source_path)
    maximum = 0.0
    checked = 0
    for fragment_path, mapping in SOURCE_MAP.items():
        fragment = pdb_coordinates(fragment_path)
        for local_idx, source_idx in mapping.items():
            delta = math.dist(fragment[local_idx], source[source_idx])
            maximum = max(maximum, delta)
            checked += 1
    backbone = pdb_coordinates(BACKBONE)
    generated_ch = math.dist(backbone[16], backbone[13])
    return {
        "mapped_atoms_checked": checked,
        "maximum_coordinate_delta_A": maximum,
        "source_coordinates_preserved_at_0.001_A": maximum <= 0.0011,
        "generated_C11_H_distance_A": generated_ch,
    }


def components(mol: ob.OBMol) -> list[list[int]]:
    unseen = set(range(1, mol.NumAtoms() + 1))
    result: list[list[int]] = []
    while unseen:
        start = unseen.pop()
        stack = [start]
        part = [start]
        while stack:
            atom = mol.GetAtom(stack.pop())
            for neighbor in ob.OBAtomAtomIter(atom):
                idx = neighbor.GetIdx()
                if idx in unseen:
                    unseen.remove(idx)
                    stack.append(idx)
                    part.append(idx)
        result.append(sorted(part))
    return result


def graph_checks(mol: ob.OBMol, allowed_undercoordinated: set[int] | None = None) -> dict:
    allowed_undercoordinated = allowed_undercoordinated or set()
    orphan_h = []
    excessive_valence = []
    undercoordinated = []
    max_valence = {1: 1, 6: 4, 7: 4, 8: 2}
    min_heavy_degree = {6: 1, 7: 1, 8: 1}
    for atom in ob.OBMolAtomIter(mol):
        idx = atom.GetIdx()
        atomic_num = atom.GetAtomicNum()
        degree = atom.GetExplicitDegree()
        valence = atom.GetExplicitValence()
        if atomic_num == 1 and degree != 1:
            orphan_h.append(idx)
        if atomic_num in max_valence and valence > max_valence[atomic_num]:
            excessive_valence.append({"index": idx, "name": atom_name(atom), "valence": valence})
        if (
            atomic_num in min_heavy_degree
            and degree < min_heavy_degree[atomic_num]
            and idx not in allowed_undercoordinated
        ):
            undercoordinated.append({"index": idx, "name": atom_name(atom), "degree": degree})
    return {
        "components": components(mol),
        "orphan_hydrogens": orphan_h,
        "excessive_valence": excessive_valence,
        "undercoordinated_heavy_atoms": undercoordinated,
    }


def shifted(old_index: int, deleted_index: int) -> int:
    if old_index == deleted_index:
        raise ValueError("deleted atom has no shifted index")
    return old_index - 1 if old_index > deleted_index else old_index


@dataclass
class Unit:
    label: str
    mol: ob.OBMol
    roles: dict[str, int]
    report: dict


def construct_unit(label: str) -> Unit:
    """Mirror the deletion/merge/bond portion of PNAB::BaseUnit::BaseUnit."""
    base = read_pdb(BASES[label])
    backbone = read_pdb(BACKBONE)
    before = {
        "base_atoms": base.NumAtoms(),
        "base_bonds": base.NumBonds(),
        "backbone_atoms": backbone.NumAtoms(),
        "backbone_bonds": backbone.NumBonds(),
    }

    base_vector = BASE_LINKER[1]
    bb_vector = BB_LINKER[1]
    base.DeleteAtom(base.GetAtom(base_vector))
    backbone.DeleteAtom(backbone.GetAtom(bb_vector))

    base_connect = shifted(BASE_LINKER[0], base_vector)
    bb_connect_in_bb = shifted(BB_LINKER[0], bb_vector)
    base_atoms_after_delete = base.NumAtoms()
    unit = ob.OBMol(base)
    unit += backbone
    bb_connect = base_atoms_after_delete + bb_connect_in_bb
    unit.AddBond(base_connect, bb_connect, 1)

    roles = {
        "BASE:attachment": base_connect,
        "BB:C3": bb_connect,
        "BB:N2": base_atoms_after_delete + shifted(BB_INTERCONNECTS[0], bb_vector),
        "BB:N26": base_atoms_after_delete + shifted(BB_INTERCONNECTS[1], bb_vector),
        "BB:C7": base_atoms_after_delete + shifted(17, bb_vector),
    }
    attachment = unit.GetBond(roles["BASE:attachment"], roles["BB:C3"])
    report = {
        "before": before,
        "deleted": {
            "base_vector": {"local_index": base_vector, "source": "C3" if label == "M" else "C27"},
            "backbone_vector": {"local_index": bb_vector, "source": "C4"},
        },
        "assembled_atoms": unit.NumAtoms(),
        "assembled_bonds": unit.NumBonds(),
        "attachment": {
            "present": attachment is not None,
            "backbone_source": "C3",
            "base_source": "C4" if label == "M" else "C28",
            "indices": [roles["BB:C3"], roles["BASE:attachment"]],
        },
        "checks": graph_checks(unit, {roles["BB:N26"]}),
    }
    return Unit(label, unit, roles, report)


def backbone_signature(unit: Unit) -> list[tuple[str, str, int]]:
    """Backbone-only graph signature by source role, independent of base atom count."""
    bb_start = min(unit.roles["BB:C3"], unit.roles["BB:N2"], unit.roles["BB:N26"])
    signature = []
    for bond in ob.OBMolBondIter(unit.mol):
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a >= bb_start and b >= bb_start:
            names = sorted((atom_name(unit.mol.GetAtom(a)), atom_name(unit.mol.GetAtom(b))))
            signature.append((names[0], names[1], bond.GetBondOrder()))
    return sorted(signature)


def combine_units(first: Unit, second: Unit, orientation_up: bool) -> dict:
    """Mirror the relevant positive/negative Chain::setupChain interconnect branch."""
    chain = ob.OBMol(first.mol)
    offset = chain.NumAtoms()
    chain += second.mol
    role = {f"{first.label}:{k}": v for k, v in first.roles.items()}
    role.update({f"{second.label}:{k}": offset + v for k, v in second.roles.items()})

    if orientation_up:
        head_key, tail_key = f"{first.label}:BB:N2", f"{second.label}:BB:N26"
    else:
        tail_key, head_key = f"{first.label}:BB:N26", f"{second.label}:BB:N2"
    head_idx, tail_idx = role[head_key], role[tail_key]
    head_id = chain.GetAtom(head_idx).GetId()
    tail = chain.GetAtom(tail_idx)
    tail_id = tail.GetId()

    hydrogen_ids = [n.GetId() for n in ob.OBAtomAtomIter(tail) if n.GetAtomicNum() == 1]
    for atom_id in hydrogen_ids:
        chain.DeleteAtom(chain.GetAtomById(atom_id))
    tail = chain.GetAtomById(tail_id)
    heavy_neighbors = [n.GetId() for n in ob.OBAtomAtomIter(tail) if n.GetAtomicNum() != 1]
    if len(heavy_neighbors) != 1:
        raise RuntimeError(f"sacrificial interconnect has {len(heavy_neighbors)} heavy neighbors")
    neighbor_id = heavy_neighbors[0]
    chain.DeleteAtom(tail)
    head = chain.GetAtomById(head_id)
    neighbor = chain.GetAtomById(neighbor_id)
    chain.AddBond(head.GetIdx(), neighbor.GetIdx(), 1)

    seam_names = [f"{head_key}", f"{second.label if orientation_up else first.label}:BB:C7"]
    chemical_phase = "Y->M" if orientation_up else "M->Y"
    checks = graph_checks(chain)
    return {
        "orientation_up": orientation_up,
        "deleted_interconnect": tail_key,
        "formed_bond": seam_names,
        "chemical_phase": chemical_phase,
        "requested_M_then_Y": chemical_phase == "M->Y",
        "atoms": chain.NumAtoms(),
        "bonds": chain.NumBonds(),
        "checks": checks,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, help="Optionally verify the original source PDB checksum")
    args = parser.parse_args()

    source_check = None
    provenance = None
    if args.source:
        digest = hashlib.sha256(args.source.read_bytes()).hexdigest().upper()
        source_check = {"path": str(args.source), "sha256": digest, "matches": digest == SOURCE_SHA256}
        if not source_check["matches"]:
            raise RuntimeError("source SHA-256 mismatch")
        provenance = coordinate_provenance(args.source)
        if not provenance["source_coordinates_preserved_at_0.001_A"]:
            raise RuntimeError("a retained fragment coordinate differs from the source")

    m_unit = construct_unit("M")
    y_unit = construct_unit("Y")
    same_backbone = backbone_signature(m_unit) == backbone_signature(y_unit)
    results = {
        "mode": "constructor-only Open Babel mirror; no pNAB search invoked",
        "source": source_check,
        "coordinate_provenance": provenance,
        "indices": {
            "Backbone.interconnects_requested": list(BB_INTERCONNECTS),
            "Backbone.linker": list(BB_LINKER),
            "M.linker": list(BASE_LINKER),
            "Y.linker": list(BASE_LINKER),
            "Backbone.fixed_bonds": [list(x) for x in FIXED_BONDS],
        },
        "M": m_unit.report,
        "Y": y_unit.report,
        "same_backbone_graph": same_backbone,
        "MY_chain_mirror": {
            "orientation_up_true": combine_units(m_unit, y_unit, True),
            "orientation_up_false": combine_units(m_unit, y_unit, False),
        },
        "binding_limitation": (
            "pnab.bind exposes neither BaseUnit nor Chain. Exact direct C++ constructor invocation is unavailable "
            "without changing/rebuilding the binding; this script mirrors Containers.cpp:469-545 and "
            "Chain.cpp:575-630 instead."
        ),
    }
    print(json.dumps(results, indent=2))

    failures = []
    for label, unit in (("M", m_unit), ("Y", y_unit)):
        checks = unit.report["checks"]
        if not unit.report["attachment"]["present"]:
            failures.append(f"{label} attachment missing")
        if len(checks["components"]) != 1 or checks["orphan_hydrogens"] or checks["excessive_valence"]:
            failures.append(f"{label} graph checks failed")
    if not same_backbone:
        failures.append("M/Y backbone graph differs")
    if failures:
        raise SystemExit("; ".join(failures))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
