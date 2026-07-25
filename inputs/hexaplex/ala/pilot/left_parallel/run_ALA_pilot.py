"""Split a pNAB Hexaplex candidate into CYP/MEP and central ALA residues."""

import argparse
from pathlib import Path

from openbabel import openbabel as ob


def postprocess(input_path, output_path):
    """Apply the recovered residue-splitting logic to one candidate."""
    input_path = Path(input_path)
    output_path = Path(output_path)

    if not input_path.is_file():
        raise FileNotFoundError(input_path)
    if output_path.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing output: {output_path}"
        )

    conv = ob.OBConversion()
    mol = ob.OBMol()
    if not conv.ReadFile(mol, str(input_path)):
        raise RuntimeError(f"Open Babel could not read {input_path}")

    chains = mol.Separate()
    if len(chains) != 6:
        raise RuntimeError(f"Expected 6 chains, found {len(chains)}")

    final_mol = ob.OBMol()

    for nchain, chain in enumerate(chains):
        delete_atom = []
        num_residues_original = chain.NumResidues()

        # Convert to a list because the loop modifies the residue count.
        for residue in list(ob.OBResidueIter(chain)):
            residue.SetNum(residue.GetNum() * 2 - 1)

            new_residue1 = chain.NewResidue()
            new_residue1.SetName("ALA")
            new_residue1.SetNum(residue.GetNum() + 1)
            new_residue1.SetChain("ABCDEF"[nchain])

            new_residue2 = chain.NewResidue()
            new_residue2.SetName(residue.GetName())
            new_residue2.SetNum(residue.GetNum() + 2)
            new_residue2.SetChain("ABCDEF"[nchain])

            for atom in ob.OBResidueAtomIter(residue):
                name = residue.GetAtomID(atom)

                if name.count("'") == 0:
                    continue
                if name.count("'") == 1:
                    new_residue1.AddAtom(atom)
                    new_residue1.SetAtomID(atom, name.strip().strip("'"))
                elif (
                    name.count("'") == 2
                    and residue.GetIdx() + 1 != num_residues_original
                ):
                    new_residue2.AddAtom(atom)
                    new_residue2.SetAtomID(atom, name.strip().strip("'"))
                elif (
                    name.count("'") == 2
                    and residue.GetIdx() + 1 == num_residues_original
                ):
                    delete_atom.append(atom)

        for atom in delete_atom:
            chain.DeleteAtom(atom)

        final_mol += chain

    final_mol.SetChainsPerceived()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if not conv.WriteFile(final_mol, str(output_path)):
        raise RuntimeError(f"Open Babel could not write {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Convert one pNAB Hexaplex candidate to central ALA."
    )
    parser.add_argument("input_candidate", help="pNAB candidate PDB")
    parser.add_argument("output_pdb", help="new ALA postprocessed PDB")
    args = parser.parse_args()
    postprocess(args.input_candidate, args.output_pdb)


if __name__ == "__main__":
    main()
