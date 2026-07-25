# Alanine Hexaplex postprocessor validation

This directory contains the first isolated ALA implementation test. It does not
change pNAB source code or any recovered GLU file.

## Source

- Archive: `C:\Users\TLITAM\Downloads\struct.zip`
- Archive SHA-256:
  `c089922e85c5bbfc20fc3256582c306e75b1f615977429247745d2370836327a`
- Orientation: `left_parallel`
- Candidate: `1_1766870.pdb`
- Candidate SHA-256:
  `ff6c71540062017f185db09754c81246d30b4518f4ec8928120e42314c619e32`

The local candidate checksum was verified against the corresponding ZIP entry.

## Scripts

- `run_GLU_reference.py` is an unchanged copy of
  `left_parallel/run.py` from the recovered archive.
- `run_ALA.py` differs from the reference by one functional line:

```diff
-        new_residue1.SetName("GLU")
+        new_residue1.SetName("ALA")
```

The recovered script normally invokes pNAB before postprocessing. To avoid a
new conformational search, each script was executed independently in a
temporary directory with a temporary in-memory `pnab` stub. The stub made
`run()` a no-op and supplied the existing candidate ID `(1, 1766870)`.
Open Babel then executed the original residue-splitting code unchanged.
Temporary directories were removed afterward.

## Results

| Property | GLU reference | ALA |
| --- | ---: | ---: |
| Output | `fixed_GLU_reference.pdb` | `fixed_ALA.pdb` |
| Atoms | 2,835 | 2,835 |
| Residues | 180 | 180 |
| Recognition residues | 45 CYP + 45 MEP | 45 CYP + 45 MEP |
| Central residues | 90 GLU | 90 ALA |

- Atom order, serial numbers, atom names, elements, residue numbers, chains,
  and coordinates are identical.
- All 2,205 CYP/MEP atoms and their coordinates are identical.
- The only output difference is `GLU` to `ALA` for the 630 atoms belonging to
  the 90 split central residues.
- Every ALA residue contains exactly `N`, `H`, `CA`, `HA`, `CB`, `C`, and `O`
  in that order.
- No ALA residue contains `CG`, `CD`, `OE1`, or `OE2`.
- GLU output SHA-256:
  `801e13a687478d966018bddf1f5264cc9651a682d8bd9db9250858d1bfbde2e8`
- ALA output SHA-256:
  `9fa93325a9cbff38808830597acd1c9f39e2dd7b245863a891e304632336a7ad`

Both Python files passed an in-memory syntax compilation check. During this
postprocessor validation, no pNAB candidate search, TLeap run, hydrogen
addition, Amber topology generation, or minimization was performed. The
separate TLeap smoke test below was run afterward.

## TLeap ALA Completion Smoke Test

### Purpose

The smoke test checked whether standard ff14SB completes the reduced ALA
residues in `fixed_ALA.pdb` while preserving the existing CYP/MEP recognition
groups and all input coordinates. It was isolated from candidate generation:
pNAB was not run, and no minimization, solvation, or ion addition was
performed.

### Environment

- AmberTools: 25.3
- TLeap executable:
  `/home/tlitam/miniforge3/envs/ambertools-smoke/bin/tleap`
- TLeap executions: one

The recovered `left_parallel/initial.in` was inspected and reduced to the
following minimal protocol:

```text
source leaprc.protein.ff14SB
loadamberparams all_CYP.frcmod
loadamberparams all_MEP.frcmod
loadoff CCYP.lib
loadoff CYP.lib
loadoff NCYP.lib
loadoff CMEP.lib
loadoff MEP.lib
loadoff NMEP.lib
addPdbResMap {
  { 0 "CYP" "NCYP" } { 1 "CYP" "CCYP" }
  { 0 "MEP" "NMEP" } { 1 "MEP" "CMEP" }
}

mol = loadpdb fixed_ALA.pdb
check mol
savepdb mol "ala_tleap_smoke.pdb"
saveAmberParm mol "ala_tleap_smoke.parm7" "ala_tleap_smoke.rst7"
quit
```

### TLeap result and warnings

TLeap completed with zero errors, 12 warnings, and zero notes. `check mol`
reported `Unit is OK`.

The 12 warnings were expected PDB-output conversions at chain termini:

- 3 `NCYP -> CYP` conversions
- 3 `NMEP -> MEP` conversions
- 6 `CALA -> ALA` conversions

Messages that terminal residues lacked `connect0` or `connect1` were expected
chain-terminal indicators. There were no missing-parameter warnings.

### Structural comparison

| Property | Input | TLeap output |
| --- | ---: | ---: |
| Atoms | 2,835 | 3,123 |
| Residues | 180 | 180 |
| ALA residues | 90 | 90 |
| CYP residues | 45 | 45 |
| MEP residues | 45 | 45 |
| `TER` records | 0 | 6 |

TLeap added 288 atoms:

- 270 ALA methyl hydrogens: `HB1`, `HB2`, and `HB3` on each of 90
  ALA residues
- 6 `OXT` atoms on C-terminal ALA residues
- 12 N-terminal hydrogens: `H2` and `H3` on each of 3 CYP and 3 MEP
  terminal residues

No input atoms were deleted or renamed. All 2,835 same-named input atoms
retained identical coordinates at PDB precision; the maximum displacement was
0.000 Å. TLeap omitted the input A-F chain IDs from its PDB output but
preserved the six chains with six `TER` records.

### ALA atom completion

The 84 internal ALA residues contain the standard ff14SB internal alanine atom
set:

```text
N H CA HA CB HB1 HB2 HB3 C O
```

The 6 C-terminal ALA residues contain the same atoms plus `OXT`. No ALA
residue is N-terminal, and no `CG`, `CD`, `OE1`, or `OE2` atoms were added.

### CYP/MEP preservation

All 2,205 CYP/MEP input atoms were preserved with identical coordinates at PDB
precision. No CYP/MEP heavy atoms were added, deleted, or renamed. The only
additions to CYP/MEP were the expected `H2` and `H3` hydrogens on the six
N-terminal recognition residues.

### Topology validation

ParmEd 4.3.1 loaded the generated topology and coordinates successfully:

| Property | Value |
| --- | ---: |
| Atoms | 3,123 |
| Residues | 180 |
| Bonds | 3,207 |
| Angles | 5,553 |
| Dihedrals | 11,478 |
| Net charge | -0.00003986 e |
| Untyped atoms | 0 |
| Missing bond types | 0 |
| Missing angle types | 0 |
| Missing dihedral types | 0 |

### Checksums

| File | SHA-256 |
| --- | --- |
| `fixed_ALA.pdb` | `9fa93325a9cbff38808830597acd1c9f39e2dd7b245863a891e304632336a7ad` |
| `ala_tleap_smoke.in` | `caa95be5cf8f500d37706c5b44d67468ca56a5b59b2e51eadf0adb7f8c90168a` |
| `ala_tleap_smoke.pdb` | `fa1b1a3d4f1f07151d051cb7f4b94c0013a9d3229c9d684e58c218ec6352d506` |
| `ala_tleap_smoke.parm7` | `f57218658fda8f08df80c1e099734ddd9bce0e94325aea4e5bd3bbcb4457f991` |
| `ala_tleap_smoke.rst7` | `92c83ee4da04e9332632287b8bbbdf1c881a708df4b4c6afc8024c7f33139893` |
| `ala_tleap_smoke.log` | `55c1389ee49231125f6fb1e096ed744931964074b04da13af00912e2719278d9` |
| `leap.log` | `5aabbfd17422cb59f94e839e4590a4393d33a4b0b4792a296c8772855d9f80ad` |

All generated smoke-test PDB, Amber topology, coordinate, and log outputs were
temporary and are not committed.

### Conclusion

The pNAB-stage reduced central scaffold is compatible with alanine. Changing
the postprocessor residue assignment from `GLU` to `ALA` is sufficient, and
standard ff14SB completes the alanines correctly while leaving the CYP/MEP
recognition geometry unchanged. No pNAB source modification or custom ALA
parameters are required for this conversion.
