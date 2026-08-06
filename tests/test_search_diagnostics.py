from __future__ import absolute_import, division, print_function

import hashlib
import json
import os
from pathlib import Path

import pytest

from pnab import bind


REPOSITORY = Path(__file__).resolve().parents[1]
INPUT_DIRECTORY = REPOSITORY / 'inputs' / 'hexaplex' / 'ala' / 'pilot' / 'left_parallel'


def _model(search_algorithm, diagnostics, diagnostics_trace, diagnostics_file):
    backbone = bind.Backbone()
    backbone.file_path = str(INPUT_DIRECTORY / 'backbone.pdb')
    backbone.interconnects = [15, 2]
    backbone.linker = [1, 4]
    backbone.fixed_bonds = [[5, 8]]

    cyp = bind.Base()
    cyp.name = 'Y'
    cyp.code = 'CYP'
    cyp.pair_name = 'M'
    cyp.file_path = str(INPUT_DIRECTORY / 'CYP_sidechain_aligned.pdb')
    cyp.linker = [2, 1]

    mep = bind.Base()
    mep.name = 'M'
    mep.code = 'MEP'
    mep.pair_name = 'Y'
    mep.file_path = str(INPUT_DIRECTORY / 'MEP_sidechain_aligned.pdb')
    mep.linker = [2, 1]

    helical = bind.HelicalParameters()
    helical.h_rise = 3.4
    helical.h_twist = -30.0
    helical.is_helical = True

    runtime = bind.RuntimeParameters()
    runtime.search_algorithm = search_algorithm
    runtime.num_steps = 100
    runtime.seed = 0
    runtime.ff_type = 'MMFF94'
    runtime.energy_filter = [1.0, 3.0, 6.0, 100.0, 1000.0]
    runtime.max_distance = 0.8
    runtime.strand = ['Y'] * 15
    runtime.is_hexad = True
    runtime.build_strand = [True] * 6
    runtime.strand_orientation = [True] * 6
    runtime.num_candidates = 3
    runtime.weighting_temperature = 300.0
    runtime.monte_carlo_temperature = 300.0
    runtime.population_size = 10
    runtime.mutation_rate = 0.75
    runtime.crossover_rate = 0.25
    runtime.dihedral_step = 90.0
    runtime.diagnostics = diagnostics
    runtime.diagnostics_trace = diagnostics_trace
    runtime.diagnostics_file = str(diagnostics_file)

    if search_algorithm == 'genetic algorithm search':
        # 10 initial-population evaluations + 9 generations * 10 offspring = 100 proposals.
        runtime.num_steps = 9

    return runtime, backbone, [cyp, mep], helical


def _hashes(directory):
    result = {}
    for path in sorted(directory.glob('candidate_*.pdb')):
        result[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return result


def _run(directory, algorithm, diagnostics, diagnostics_trace):
    directory.mkdir()
    diagnostics_file = directory / 'diagnostics.json'
    model = _model(algorithm, diagnostics, diagnostics_trace, diagnostics_file)
    previous_directory = Path.cwd()
    try:
        os.chdir(str(directory))
        output = bind.run(*model, 'candidate', False)
    finally:
        os.chdir(str(previous_directory))
    summary = json.loads(diagnostics_file.read_text()) if diagnostics_file.exists() else None
    return output, _hashes(directory), summary


@pytest.mark.parametrize(
    'algorithm,expected_proposals',
    [
        ('random search', 100),
        ('weighted random search', 100),
        ('monte carlo search', 100),
        ('weighted monte carlo search', 100),
        ('genetic algorithm search', 100),
        ('systematic search', 256),
    ],
)
def test_search_diagnostics_are_observational(tmp_path, monkeypatch, algorithm, expected_proposals):
    monkeypatch.setenv('PNAB_COMMIT', 'test-commit')
    monkeypatch.setenv('PNAB_CPU_COUNT', '1')

    plain_output, plain_hashes, plain_summary = _run(
        tmp_path / 'plain', algorithm, False, False)
    trace_output, trace_hashes, trace_summary = _run(
        tmp_path / 'trace', algorithm, False, True)
    diagnostic_output, diagnostic_hashes, diagnostic_summary = _run(
        tmp_path / 'diagnostic', algorithm, True, True)

    # Neither aggregate diagnostics nor proposal tracing may affect termination,
    # accepted rows, accepted coordinates, or candidate file content.
    assert plain_summary is None
    assert plain_output == trace_output == diagnostic_output
    assert plain_hashes == trace_hashes == diagnostic_hashes

    # Full diagnostics and trace-only mode must observe the identical proposals.
    assert trace_summary['proposal_trace'] == diagnostic_summary['proposal_trace']
    assert trace_summary['counters'] == diagnostic_summary['counters']
    assert trace_summary['stage_funnel'] == diagnostic_summary['stage_funnel']
    assert len(diagnostic_summary['proposal_trace']) == 100
    assert diagnostic_summary['counters']['proposals'] == expected_proposals
    assert diagnostic_summary['counters']['torsion_vectors_proposed'] == expected_proposals
    assert diagnostic_summary['counters']['closure_distance_evaluations'] == expected_proposals
    assert diagnostic_summary['rotors']['count'] == 4
    assert diagnostic_summary['seed'] == 0
    assert diagnostic_summary['cpu_count'] == 1
    assert diagnostic_summary['commit'] == 'test-commit'

    funnel = diagnostic_summary['stage_funnel']
    assert funnel['distance_gate_passed'] == funnel['full_chain_constructions']
    assert funnel['full_chain_constructions'] == funnel['bond_evaluations']
    assert funnel['bond_evaluations'] >= funnel['angle_evaluations']
    assert funnel['angle_evaluations'] >= funnel['torsion_evaluations']
    assert funnel['torsion_evaluations'] >= funnel['vdw_evaluations']
    assert funnel['vdw_evaluations'] >= funnel['total_energy_evaluations']
    assert funnel['total_energy_evaluations'] >= funnel['accepted']

    if 'monte carlo' in algorithm:
        monte_carlo = diagnostic_summary['monte_carlo']
        assert monte_carlo['attempted_transitions'] == 100
        assert (monte_carlo['transitions_accepted_by_distance_rule']
                + monte_carlo['transitions_rejected_by_distance_rule']) == 100
        assert sum(monte_carlo['rotor_change_counts']) == 200

    if 'weighted' in algorithm:
        weighted = diagnostic_summary['weighted']
        assert len(weighted['distributions']) == 4
        assert all(item['checksum'] for item in weighted['distributions'])

    if algorithm == 'genetic algorithm search':
        genetic = diagnostic_summary['genetic_algorithm']
        assert genetic['initial_population_evaluations'] == 10
        assert genetic['offspring_evaluations'] == 90
        assert genetic['generations_completed'] == 9
        assert len(genetic['generation_summaries']) == 9

    if algorithm == 'systematic search':
        systematic = diagnostic_summary['systematic']
        assert systematic['grid_points_visited'] == 256
        assert systematic['per_rotor_grid_count'] == [4, 4, 4, 4]


def test_angle_term_diagnostics_serialize_and_reconcile(tmp_path, monkeypatch):
    monkeypatch.setenv('PNAB_COMMIT', 'test-commit')
    monkeypatch.setenv('PNAB_CPU_COUNT', '1')
    directory = tmp_path / 'angle-terms'
    directory.mkdir()
    diagnostics_file = directory / 'diagnostics.json'
    model = _model('random search', True, False, diagnostics_file)
    runtime = model[0]
    runtime.num_steps = 1
    runtime.max_distance = 100.0
    runtime.energy_filter = [1.0e9, 3.0, 6.0, 100.0, 1000.0]

    previous_directory = Path.cwd()
    try:
        os.chdir(str(directory))
        bind.run(*model, 'candidate', False)
    finally:
        os.chdir(str(previous_directory))

    summary = json.loads(diagnostics_file.read_text())
    report = summary['angle_energy_terms']
    terms = report['terms']
    assert terms
    assert report['capture_policy'] == 'minimum_angle_energy_evaluated_structure'
    assert report['energy_unit'] == 'kcal/mol'
    assert report['angle_unit'] == 'degree'
    assert report['per_term_condition_exists'] is False
    assert sum(term['energy_contribution'] for term in terms) == pytest.approx(
        report['summed_term_energy'], abs=1.0e-12)
    assert report['summed_term_energy'] == pytest.approx(
        report['aggregate_angle_energy'], abs=1.0e-9)
    assert report['aggregate_angle_energy'] == pytest.approx(
        summary['minimum_observed_energies']['angle'], abs=1.0e-12)
    for term in terms:
        assert len(term['atom_indices']) == 3
        assert len(term['atoms']) == 3
        assert term['reference_angle_degrees'] is not None
        assert term['force_constant'] is not None
        assert term['crosses_per_term_condition'] is None
        assert term['structural_location'].startswith('periodic_interconnect')
        assert all(atom['source_molecule'] for atom in term['atoms'])
        assert all(atom['source_atom_index'] > 0 for atom in term['atoms'])
        assert all(atom['source_atom_name'] for atom in term['atoms'])
        assert all(atom['residue_name'] and atom['residue_number'] > 0
                   and atom['chain_identifier'] for atom in term['atoms'])
