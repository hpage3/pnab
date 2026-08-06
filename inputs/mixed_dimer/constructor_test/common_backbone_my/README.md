# Mixed-dimer common-backbone constructor test

## Purpose

This directory is an isolated, reversible topology diagnostic for representing the
`MelDab-Glu-CyDab-Ala` repeat with normal pNAB Backbone + Base construction. It is
not a production input set. No conformational search, candidate generation, TLeap,
minimization, or stability test was run.

The intended pNAB sequence is `MYMY...`, where one sequence position represents two
chemical residues:

- `M` = MelDab followed by a reduced, alanine-like Glu spacer.
- `Y` = CyDab followed by Ala.

Both identities use the same common Backbone geometry derived from the source
MelDab-Glu half. The Glu `C11` carbon is capped as a methyl-like carbon during pNAB;
the full Glu side chain would be restored only after candidate generation.

## Provenance

Source:

```text
C:\Users\hpage3\research\mixed_dimer\source_inputs\ANT46_20260803\ANT 46 tMD.pdb
SHA-256: 096DD900FD1719BC9A5C7AFB0A7A5092C3461141AE8A7D347539C136D3010C46
```

All retained heavy atoms preserve their source coordinates. Source hydrogens were
retained when compatible with the reduced graph. One hydrogen, Backbone local atom
16 (`HCS`), was generated to replace the removed `C11-C12` bond: it lies along the
source `C11 -> C12` bond direction at a `C-H` distance of 1.090 A. The sacrificial
Backbone `C4`, M-base `C3`, and Y-base `C27` atoms carry no hydrogens.

Diagnostic fragment hashes:

| File | SHA-256 |
|---|---|
| `common_backbone.pdb` | `A16CD6EDE91F63FAF434BA56390D17D6EBCA0F13B4921FB2791AB9FBF13B1E94` |
| `M_base.pdb` | `9F76418536C2E1D6B69BC5E53B46A397BC02AC2D1E337CA019034B6765235C8A` |
| `Y_base.pdb` | `41FF6C74209D2594C0D3334DF6A54FC3F58218AE14DF7B12EC0BE102BDCB7188` |

## Source-to-fragment mappings

### Common Backbone

| Local | Source | Role |
|---:|---|---|
| 1 | `N2` | sacrificial tail for the verified normal/`true` convention |
| 2-3 | `H46,H47` | `N2` hydrogens |
| 4 | `C3` | retained Backbone/Base linker atom |
| 5 | `H48` | `C3` hydrogen |
| 6 | `C4` | sacrificial Backbone vector atom; no hydrogen |
| 7-8 | `C1,O24` | MelDab carbonyl |
| 9-10 | `N9,H54` | Glu amide N-H |
| 11-12 | `C10,H55` | Glu alpha carbon and source hydrogen |
| 13-15 | `C11,H56,H57` | retained one-carbon Glu stub and source hydrogens |
| 16 | generated `HCS` | third methyl-like `C11` hydrogen |
| 17-18 | `C7,O8` | Glu carbonyl |
| 19-20 | `N26,H65` | retained head for the verified normal/`true` convention |

Removed Glu atoms: `C12,C13,O14,O15` and their attached hydrogens. The source table
has no atom `C15`; “C12-C15” in the task is interpreted chemically as the remainder
of the numbered Glu carboxylate branch, `C12-C13(O14,O15)`.

### M Base

| Local atoms | Source atoms | Role |
|---|---|---|
| 1 | `C3` | sacrificial Base vector atom; no hydrogen |
| 2-7 | `C4,H49,H50,C5,H51,H52` | permanently retained two-carbon exit arm |
| 8-9 | `N6,H53` | recognition linker N-H |
| 10-21 | `C16,N17,C18,N19,C20,N21,N22,H61,H62,N23,H63,H64` | melamine group |

### Y Base

| Local atoms | Source atoms | Role |
|---|---|---|
| 1 | `C27` | sacrificial Base vector atom; no hydrogen |
| 2-7 | `C28,H67,H68,C29,H69,H70` | permanently retained two-carbon exit arm |
| 8-18 | `N30,C37,N38,H76,C39,N40,H77,C41,O42,O43,O44` | cyanurate group |

## Final one-based fragment indices

| pNAB option | Indices | Meaning |
|---|---:|---|
| `Backbone.linker` | `[4, 6]` | retained `C3`, sacrificial `C4` |
| `Backbone.interconnects` verified | `[19, 1]` | head `N26`, tail `N2`; normal `true` assembly preserves `MY` as N-to-C order |
| M `Base.linker` | `[2, 1]` | retained `C4`, sacrificial `C3` |
| Y `Base.linker` | `[2, 1]` | retained `C28`, sacrificial `C27` |
| `Backbone.fixed_bonds` | `[[7, 9]]` | internal peptide bond `C1-N9` |

The source `C7-N26` bond is not listed as fixed because it is already the peptide
carbonyl-to-nitrogen bond in the common template. With `[19,1]`, pNAB retains this
`N26`, deletes the next unit's duplicate `N2`, and adds `N26-C3(next)`. Chemically,
the surviving seam is therefore `C7(previous)-N26-C3(next)`.

## Constructor diagnostic

The installed `pnab.bind` module exposes the `Backbone` and `Base` option containers
but does not expose the C++ `BaseUnit` or `Chain` classes. Direct constructor-only
invocation is therefore unavailable without changing and rebuilding the binding.
That would exceed this minimal test's scope.

`diagnose_constructor.py` uses Open Babel from the same pNAB conda environment and
mirrors only the relevant topology operations:

- BaseUnit vector deletion, molecule merge, and attachment-bond formation from
  `pnab/src/Containers.cpp:469-545` (deletion at line 527 and bond formation at 538).
- Chain interconnect selection and sacrificial-tail deletion from
  `pnab/src/Chain.cpp:575-635` (`DeleteAtom(tail)` at line 632).
- The binding exposes `Backbone` and `Base` at `pnab/src/binder.cpp:638-653`, but no
  `BaseUnit` or `Chain` binding follows.

The diagnostic deliberately never calls `pnab.bind.run`, `evaluate_two_class`, or a
search routine, and it writes no assembled structure.

## Commands run

```powershell
Get-FileHash -Algorithm SHA256 'C:\Users\hpage3\research\mixed_dimer\source_inputs\ANT46_20260803\ANT 46 tMD.pdb'

& 'C:\Users\Public\hexaplex-tools\miniforge3\envs\pnab\python.exe' -m py_compile inputs\mixed_dimer\constructor_test\common_backbone_my\diagnose_constructor.py

& 'C:\Users\Public\hexaplex-tools\miniforge3\envs\pnab\python.exe' inputs\mixed_dimer\constructor_test\common_backbone_my\diagnose_constructor.py --source 'C:\Users\hpage3\research\mixed_dimer\source_inputs\ANT46_20260803\ANT 46 tMD.pdb'

Get-FileHash -Algorithm SHA256 inputs\mixed_dimer\constructor_test\common_backbone_my\*.pdb
```

Two initial diagnostic attempts stopped before reading any molecule because direct
environment-Python invocation had not initialized Open Babel's Windows plugin and
DLL paths. The script now performs that initialization explicitly before reading the
fragments. No search was invoked during those failed attempts.

## Results

| Check | M | Y |
|---|---:|---:|
| Input Base atoms/bonds | 21 / 21 | 18 / 18 |
| Input Backbone atoms/bonds | 20 / 19 | 20 / 19 |
| Assembled BaseUnit-mirror atoms/bonds | 39 / 39 | 36 / 36 |
| Intended attachment | common `C3-M C4` | common `C3-Y C28` |
| Attachment present | yes | yes |
| Connected components | 1 | 1 |
| Orphan hydrogens | 0 | 0 |
| Excessive-valence atoms | 0 | 0 |

The assembled M and Y units have identical Backbone atom graphs. Both recognition
groups remain attached after deletion of their sacrificial vector atoms.

The two-unit topology mirror gives 73 atoms and 74 bonds, one connected component,
and no orphan hydrogens or excessive-valence atoms in either orientation branch.
The original mirror deliberately tested the conceptual interconnect order
`[N2,N26] = [1,19]`. Its phase result is correct for that order:

| `strand_orientation` branch | Deleted atom | Seam formed | Covalent phase |
|---|---|---|---|
| `true` / up | Y-unit `N26` | Y `C7` - M `N2` | Y -> M (not requested) |
| `false` / down | M-unit `N26` | M `C7` - Y `N2` | M -> Y (requested) |

Thus `[N2,N26]` plus the requested `MY` phase is compatible with the down-orientation
branch, not the normal up branch. This is a direct consequence of the head/tail
selection in `Chain::setupChain`; the diagnostic does not silently reverse the
interconnect order.

## Verified orientation and sequence convention

Source inspection is definitive; no standalone C++ test was required.

`Backbone.interconnects` is explicitly documented as `{head, tail}` in
`pnab/src/Containers.h:488-507`. `BaseUnit` preserves that order when it stores the
adjusted interconnect indices (`pnab/src/Containers.cpp:568-573`). The first item is
therefore not “the retained atom” in an orientation-independent sense: `Chain`
chooses head and tail from adjacent units according to strand orientation.

For `strand = MY`, pNAB performs the following before considering orientation:

1. `getBasesFromStrand` returns M then Y without reversing the vector
   (`pnab/src/Containers.cpp:443-450`).
2. `Chain` constructs BaseUnits in that same M, Y order
   (`pnab/src/Chain.cpp:55-62` and `481-523`).
3. It appends the M molecule first and Y molecule second for both orientations
   (`pnab/src/Chain.cpp:532-549`).
4. Coordinate placement also loops over index 0 then index 1 for both orientations
   (`pnab/src/Chain.cpp:912-983`). A false orientation reflects coordinates but does
   not swap the placement loop.

With the verified peptide interconnect order `[N26,N2] = [19,1]`:

| Orientation | First placed unit | Retained head | Sacrificial tail | New constructor bond | Chemical carbonyl-to-N seam | Final N-to-C recognition order |
|---|---|---|---|---|---|---|
| `true` | M, then Y | M-unit `N26` | Y-unit `N2` | M `N26` - Y `C3` | M `C7` - M-template `N26` (the N of the following Y residue) | M then Y |
| `false` | M, then Y | Y-unit `N26` | M-unit `N2` | Y `N26` - M `C3` | Y `C7` - Y-template `N26` (the N of the following M residue) | Y then M |

The false branch is an intentionally reversed strand, not merely a reflected copy:

- True joins unit `i` head to unit `i+1` tail; false joins unit `i+1` head to unit
  `i` tail (`pnab/src/Chain.cpp:575-590`).
- True numbers residues in vector order; false assigns reversed residue numbers
  (`pnab/src/Chain.cpp:532-545`).
- False reflects both base and Backbone coordinates (`pnab/src/Chain.cpp:920-980`).
- Accepted output reverses atom/residue blocks for false strands so PDB ordering
  follows the inverted strand (`pnab/src/Chain.cpp:116-120` and `266-295`).
- Seam metadata explicitly records true as repeat `i -> i+1` and false as
  `i+1 -> i` (`pnab/src/Chain.cpp:719-730`).

Existing inputs independently confirm the convention. DNA uses interconnects
`[O3',O5T] = [10,1]` (`pnab/data/DNA.yaml:1-9`; atom identities in
`pnab/data/DNA_backbone.pdb:1-10`) and orientations `[true,false]` for an
antiparallel duplex (`pnab/data/DNA.yaml:107-114`; explanatory UI text at
`pnab/driver/options.py:744-750`). The historical peptide Backbone likewise uses
`[N'',N] = [15,2]` (`inputs/hexaplex/ala/pilot/left_parallel/options_ALA_pilot.yaml:1-11`;
atom identities at `backbone.pdb:4` and `backbone.pdb:17`). The periodic-seam test
expects true-orientation seams `1->2`, `2->3`, and so on
(`tests/test_periodic_seam_geometry.py:45-55`).

Therefore the apparent reversal was not a mirror error. It was caused by using the
interconnect array in reverse of pNAB's head/tail convention. For a finite `MY`
strand intended to be Mel-bearing then Cy-bearing in chemical N-to-C order, use:

```text
Backbone.interconnects = [19, 1]  # [N26, N2] = [head, tail]
strand = MY
strand_orientation = true
```

Using `[1,19]` with `false` happens to restore M-to-Y chemical order by applying two
reversals, but it is not the normal or recommended representation.

## Limitations and unresolved issues

- Direct C++ `BaseUnit` and `Chain` construction was not run. The control flow,
  documented `{head,tail}` contract, canonical DNA example, historical peptide
  example, residue/output reversal, and seam-direction tests all agree, so the
  requested fallback standalone constructor test was unnecessary.
- The PDB REMARK records and current mirror constants preserve the original
  `[N2,N26]` hypothesis for diagnostic provenance. They must not be copied into a
  future options file; the verified option order is `[19,1]`.
- Alignment coordinates were not evaluated. The diagnostic verifies topology only.
- The generated `C11` methyl hydrogen is a geometrically sensible temporary cap, not
  a force-field-optimized position.
- No force-field typing, energy evaluation, helical placement, stability assessment,
  or candidate generation was performed.

## Minimal MY YAML smoke test

`options_MY_smoke.yaml` was validated without calling `pnab.bind.run`, `pNAB.run`,
or `ConformationSearch.run`. Relative paths resolve from this directory, and the
validated settings preserve:

```text
Backbone.interconnects = [19, 1]
Backbone.linker = [4, 6]
M Base.linker = [2, 1]
Y Base.linker = [2, 1]
Backbone.fixed_bonds = [[7, 9]]
strand = MY
build_strand = [true, false, false, false, false, false]
strand_orientation = [true, false, false, false, false, false]
```

The repository naming convention is confirmed: `M`/`MEP` is melamine-bearing and
`Y`/`CYP` is cyanurate-bearing. Reciprocal `pair_name` values are inert here because
no complementary strand index (B, D, or F) is requested.

The constructor mirror still gives 39 atoms/39 bonds for M and 36 atoms/36 bonds for
Y, with one connected component and no orphan hydrogens or excessive valences.
Open Babel finds eight raw M rotors and seven raw Y rotors. After applying the same
fixed-bond and base-internal filtering as `ConformationSearch.cpp:151-184`, both
identities have the same four searchable central bonds:

| Rotor role | M assembled indices | Y assembled indices |
|---|---:|---:|
| arm attachment to common Backbone | `1-24` (`C4-C3`) | `1-21` (`C28-C3`) |
| recognition-residue `C3-C1` | `24-26` | `21-23` |
| spacer `N9-C10` | `28-30` | `25-27` |
| spacer `C10-C7` | `30-36` | `27-33` |

The fixed internal peptide bond `C1-N9` maps to M indices `26-28` and Y indices
`23-25`; Open Babel detects it as a rotor candidate, and pNAB filtering excludes it.
The raw-count difference is confined to base-internal bonds (three excluded for M,
two for Y) and does not create a searchable-topology mismatch.
