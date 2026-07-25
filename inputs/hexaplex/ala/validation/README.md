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

Both Python files passed an in-memory syntax compilation check. No pNAB
candidate search, TLeap run, hydrogen addition, Amber topology generation, or
minimization was performed.

## Next step

After review, run a single isolated TLeap smoke test on `fixed_ALA.pdb` using
standard ff14SB ALA and the unchanged CYP/MEP libraries, then verify that only
ALA hydrogens and expected terminal atoms are added.
