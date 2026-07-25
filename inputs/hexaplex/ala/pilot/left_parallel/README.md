# Alanine Hexaplex left-parallel production pilot

## Purpose

This directory defines a small, isolated pilot of the real
pNAB-to-ALA-postprocessor-to-TLeap workflow. The pilot uses one recovered
left-parallel Hexaplex geometry and a deliberately limited random-search
budget. It is a technical pipeline check, not a production conformational
search or a claim of chemical stability.

The first 100,000-step search found no accepted candidates. In accordance with
the pilot stop condition, the search was not expanded and neither the ALA
postprocessor nor TLeap was run on a new candidate.

## Provenance

- Recovered archive: `C:\Users\TLITAM\Downloads\struct.zip`
- Archive SHA-256:
  `c089922e85c5bbfc20fc3256582c306e75b1f615977429247745d2370836327a`
- Recovered orientation: `left_parallel`
- pNAB repository commit:
  `cb165f8ea081048ae6bfb750119d95f7739a481f`
- pNAB environment: `pnab`
- Python: 3.10.20
- Open Babel: 3.1.0
- AmberTools: 25.3
- TLeap executable:
  `/home/tlitam/miniforge3/envs/ambertools-smoke/bin/tleap`

The three molecular PDB inputs and all custom Amber libraries and parameter
files are byte-identical copies of the corresponding recovered
`left_parallel` files.

## Source layout

```text
inputs/hexaplex/ala/pilot/left_parallel/
├── README.md
├── options_ALA_pilot.yaml
├── run_ALA_pilot.py
├── tleap_ALA_pilot.in
├── backbone.pdb
├── CYP_sidechain_aligned.pdb
├── MEP_sidechain_aligned.pdb
├── CYP.lib
├── NCYP.lib
├── CCYP.lib
├── MEP.lib
├── NMEP.lib
├── CMEP.lib
├── all_CYP.frcmod
└── all_MEP.frcmod
```

Generated files are isolated under:

```text
runs/hexaplex/ala/pilot/left_parallel/
```

That directory contains a narrow `.gitignore`; generated candidates, CSV
results, postprocessed structures, Amber files, and logs are not committed.

## Pilot parameters

`options_ALA_pilot.yaml` preserves the recovered backbone topology,
interconnects, linker, fixed bond, CYP/MEP definitions and pairing,
left-parallel strand settings, MMFF94 force field, energy filters, 15-residue
strand, and six-strand Hexaplex construction.

The recovered configuration already fixed the geometry at:

- `h_rise`: 3.4 Å
- `h_twist`: -30°
- `rise`: represented by the helical `h_rise` setting
- `twist`: represented by the helical `h_twist` setting

Only the following search-budget values changed:

| Parameter | Recovered GLU | ALA pilot |
| --- | ---: | ---: |
| `num_candidates` | 10 | 3 |
| `num_steps` | 10,000,000 | 100,000 |

The random-search seed remains 0. Molecular input paths were changed to
relative paths that resolve from the isolated run directory. pNAB writes to
its working directory, so running from the pilot run directory directs all
generated output there without changing pNAB.

## Input and rotor validation

pNAB option validation passed, every relative path resolved to an existing
source file, and the molecular files retained the recovered atom and bond
graphs:

| Input | Atoms | Bonds |
| --- | ---: | ---: |
| `backbone.pdb` | 16 | 15 |
| `CYP_sidechain_aligned.pdb` | 18 | 18 |
| `MEP_sidechain_aligned.pdb` | 21 | 21 |

The recovered one-based atom mappings remain valid:

- Backbone interconnects `[15, 2]`: terminal `N''` and `N`
- Backbone linker `[1, 4]`: `CA` and vector `CB`
- Backbone fixed bond `[5, 8]`: peptide `C-N'`
- CYP and MEP linkers `[2, 1]`: `CB-CA`

A diagnostic using the committed pNAB `BaseUnit` assembly and Open Babel rotor
logic found four search rotors for the CYP-bearing monomer:

| Search rotor | Assembled indices | Central bond |
| --- | --- | --- |
| 1 | 1-18 | CYP recognition-bearing `CB-CA` attachment |
| 2 | 18-21 | CYP backbone `CA-C` |
| 3 | 24-26 | Central residue `N-CA` |
| 4 | 26-29 | Central residue `CA-C` |

The assembled peptide `C-N` bond at indices 21-24 is the transformed
`fixed_bonds: [5, 8]` entry and was excluded. The four-rotor count matches the
four dihedral columns in the recovered GLU `results.csv`; no unexpected rotor
topology change was found.

## ALA postprocessor

`run_ALA_pilot.py` accepts an input candidate path and a distinct output path.
It refuses to overwrite an existing output and does not invoke pNAB. Its
residue-splitting loop is based on the validated ALA postprocessor and assigns
the central residue with:

```python
new_residue1.SetName("ALA")
```

The script passed Python syntax compilation. It was not run in this pilot
because pNAB produced no candidate.

## TLeap template

`tleap_ALA_pilot.in` sources ff14SB, loads the recovered CYP/MEP libraries and
frcmods, applies the recovered terminal residue map, loads
`fixed_ALA.pdb`, runs `check`, and writes a PDB, `parm7`, and `rst7`.
It contains no solvation, ions, or minimization.

TLeap was available but was not run because there was no new candidate to
postprocess.

## Exact pNAB command

The command was executed once from
`runs/hexaplex/ala/pilot/left_parallel/`:

```bash
/usr/bin/time \
  -f "wall_seconds=%e\nuser_seconds=%U\nsystem_seconds=%S" \
  -o pnab_time.txt \
  env PYTHONPATH=/home/tlitam/research/pnab \
  /home/tlitam/miniforge3/envs/pnab/bin/python \
  -c 'import pnab; run=pnab.pNAB("/home/tlitam/research/pnab/inputs/hexaplex/ala/pilot/left_parallel/options_ALA_pilot.yaml"); run.run(number_of_cpus=1)' \
  >pnab_stdout.log 2>pnab_stderr.log
```

Runtime:

- Wall: 43.43 seconds
- User: 44.03 seconds
- System: 0.16 seconds

## Candidate result

- Requested candidates: 3
- Accepted candidates: 0
- Candidate identifiers: none
- Candidate PDB files: none
- stderr: empty
- Final pNAB messages:
  `Run is complete. 0 out of 3 conformers are found` and
  `Maximum number of steps is exceeded.`

`results.csv` contains only its start and end timestamps. Consequently, no
new-candidate energies, search dihedrals, ALA postprocessing results, TLeap
results, topology inspection, or structural sanity measurements are
available. These stages were intentionally skipped rather than applied to an
old recovered candidate.

The negative result is unsurprising at this budget: the recovered run accepted
2 candidates in 10,000,000 steps, whereas this pilot used 1% of that search
budget.

## Checksums

### Committable source inputs

| File | SHA-256 |
| --- | --- |
| `backbone.pdb` | `dbbf4714f35b2314ae78f66e6d7f743065d614250f6a3bf781d834eadd4af843` |
| `CYP_sidechain_aligned.pdb` | `829a95edb8e7bdde1fad47f5811fd1e5c350e813782aaad255bdc3c08603b11e` |
| `MEP_sidechain_aligned.pdb` | `4818d2853fed69691f2f244216bf8ce8cbec036532d56ef1cf9a2a69d1531f5d` |
| `CYP.lib` | `b74ddd39590b9ab0808db18bfd81b6626475fc5e070f2f3f21ae095e62f6e747` |
| `NCYP.lib` | `2583d0d2eea5a50ffaccab0e0d577c7a6cdb6a056405db611051b03ba2836f79` |
| `CCYP.lib` | `18d8a675f12e5fc6319e9e8d5ea50004f38448d346028ecf31823307568b1937` |
| `MEP.lib` | `75b2422f5f6db32479edd46e86c35c6ccc54097cf086d82a9b0efd0b41a07dbc` |
| `NMEP.lib` | `a1474730ccec4e429f5523cfbfac5af1402923fa1ec5ffd93c2a8820b27e402a` |
| `CMEP.lib` | `1362c86ef89b574717d18f3467aafab45d8981e9d97ae28cbb9f7efcfcdddfe0` |
| `all_CYP.frcmod` | `a517f03c879482f00a9c5134f10d4ddb3069f1285558a9ce84ca961e7dfda940` |
| `all_MEP.frcmod` | `43548440c7164b025e3373aa9d650f3da9b143c3998b450315b837c7a1ab6947` |
| `options_ALA_pilot.yaml` | `37504b3dba9c00ad8423283dd685f17a5440cfd9a8dde057f16554944847b2df` |
| `run_ALA_pilot.py` | `afb9e28a46b55abcb9166b6a0e4710c8b43428b069fd885356e0f54bf72b8538` |
| `tleap_ALA_pilot.in` | `0e6f0517c9e4875235fa11979b2dd02118ad7e9bc10dc3e2f8c4f1f2872c6ec3` |

### Generated, ignored run records

| File | SHA-256 |
| --- | --- |
| `results.csv` | `52ed57982e00d03c514bf1768ccf342bdcc3de30794457139ac29e474d35170a` |
| `prefix.yaml` | `6cf5001c2047a5af67e5ec0f1d3a0dc3605495dbe5f27886c7028e6cfce8cb4a` |
| `pnab_stdout.log` | `7099bb5c63393615ff9956b20f511ce325c8fba78589fa5b583c66aed9b49944` |
| `pnab_stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `pnab_time.txt` | `451a153ace0f64d383f2d1088839f6029a03e3d8e17a96f344eac83f892f4edb` |

## Limitations and next scale-up

This run verifies input recovery, path isolation, pNAB startup, option
validation, topology assembly, rotor detection, and bounded-search execution.
It does not yet verify the new-candidate ALA postprocessing or TLeap stages.

The next smallest useful checkpoint is one separately approved run at
1,000,000 steps, retaining the same orientation, geometry, seed, filters, and
three-candidate cap. This is ten times the pilot budget but only one tenth of
the recovered search budget. It should not be interpreted as likely to find
three candidates, and it must not be started automatically. If it also finds
none, the acceptance rate of the recovered 10,000,000-step run should guide a
deliberate production-budget decision.
