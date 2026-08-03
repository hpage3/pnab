/**@file
 * @brief Deterministic two-class CYP/MEP conformer evaluation.
 */

#include "TwoClassEvaluator.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <openbabel/obconversion.h>
#include <openbabel/obiter.h>

using namespace std;
using namespace PNAB;
using namespace OpenBabel;

namespace {
string trimAtomName(const string &value) {
    size_t first = value.find_first_not_of(" \t\r\n");
    if (first == string::npos)
        return "";
    size_t last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

string sourceAtomRole(OBMol &molecule, int index) {
    OBAtom *atom = molecule.GetAtom(index);
    OBResidue *residue = atom ? atom->GetResidue() : nullptr;
    if (!residue)
        return "";
    return trimAtomName(residue->GetAtomID(atom));
}

string schemaMismatch(size_t rotor_index, const string &field) {
    ostringstream message;
    message << "CYP/MEP rotor schema mismatch at retained rotor "
            << rotor_index + 1 << ": " << field;
    return message.str();
}
}

TwoClassEvaluator::TwoClassEvaluator(RuntimeParameters runtime_params, Backbone backbone,
                                     HelicalParameters helical_params, Bases bases)
    : runtime_params_(runtime_params), backbone_(backbone),
      helical_params_(helical_params), bases_(bases) {
    if (runtime_params_.strand.empty())
        throw runtime_error("Two-class evaluator requires a non-empty strand");
    if (!runtime_params_.is_hexad)
        throw runtime_error("Two-class evaluator requires is_hexad=true");
    if (runtime_params_.build_strand.size() != 6 ||
        any_of(runtime_params_.build_strand.begin(), runtime_params_.build_strand.end(),
               [](bool value) { return !value; }))
        throw runtime_error("Two-class evaluator requires all six strands A-F");

    string cyp_name = runtime_params_.strand[0];
    transform(cyp_name.begin(), cyp_name.end(), cyp_name.begin(), ::tolower);
    cyp_base_ = bases_.getBaseFromName(cyp_name);
    mep_base_ = bases_.getBaseFromName(cyp_base_.getBasePairName());
    if (cyp_base_.getCode() != "CYP" || mep_base_.getCode() != "MEP")
        throw runtime_error("Two-class evaluator requires strand[0]=CYP and its pair=MEP");
}

unique_ptr<TwoClassEvaluator::ClassUnitState>
TwoClassEvaluator::makeClassUnit(const string &label, Base base) {
    unique_ptr<ClassUnitState> state(new ClassUnitState());
    state->label = label;
    state->atom_roles.push_back("");
    OBMol base_source = base.getMolecule();
    for (unsigned index = 1; index <= base_source.NumAtoms(); ++index) {
        if (index != base.linker[1])
            state->atom_roles.push_back(sourceAtomRole(base_source, index));
    }
    OBMol backbone_source = backbone_.getMolecule();
    for (unsigned index = 1; index <= backbone_source.NumAtoms(); ++index) {
        if (index != backbone_.linker[1])
            state->atom_roles.push_back(sourceAtomRole(backbone_source, index));
    }
    state->base_unit = BaseUnit(base, backbone_, runtime_params_.glycosidic_bond_distance);
    state->molecule = state->base_unit.getMol();
    if (state->atom_roles.size() != state->molecule.NumAtoms() + 1)
        throw runtime_error(label + " source atom-role mapping does not match BaseUnit atom count");
    auto endpoints = state->base_unit.getBackboneLinkers();
    state->closure_endpoints = {{static_cast<unsigned>(endpoints[0]),
                                 static_cast<unsigned>(endpoints[1])}};

    auto base_range = state->base_unit.getBaseIndexRange();
    OBBitVec fixed_atoms(state->molecule.NumAtoms());
    for (unsigned i = static_cast<unsigned>(base_range[0]); i <= base_range[1]; ++i)
        fixed_atoms.SetBitOn(i);

    if (!state->rotor_list.Setup(state->molecule))
        throw runtime_error(label + " OBRotorList setup failed");
    state->rotor_list.SetFixAtoms(fixed_atoms);
    state->rotor_list.SetRotAtomsByFix(state->molecule);

    auto fixed_bonds = state->base_unit.getFixedBonds();
    OBRotorIterator iterator;
    OBRotor *rotor = state->rotor_list.BeginRotor(iterator);
    while (rotor) {
        vector<int> quartet = rotor->GetDihedralAtoms();
        unsigned a1 = static_cast<unsigned>(quartet[1]);
        unsigned a2 = static_cast<unsigned>(quartet[2]);
        bool retain = true;
        for (auto fixed : fixed_bonds) {
            if ((a1 == fixed[0] && a2 == fixed[1]) ||
                (a1 == fixed[1] && a2 == fixed[0]))
                retain = false;
        }
        if (a1 < base_range[1] && a2 < base_range[1])
            retain = false;

        if (retain) {
            state->retained_rotors.push_back(rotor);
            RotorSchemaEntry entry;
            entry.quartet_indices = quartet;
            for (int index : quartet)
                entry.quartet_roles.push_back(state->atom_roles[index]);
            entry.central_atom_roles = {entry.quartet_roles[1], entry.quartet_roles[2]};
            OBBond *bond = state->molecule.GetBond(a1, a2);
            entry.bond_order = bond ? bond->GetBondOrder() : 0;
            const vector<int> &rotating_atoms =
                static_cast<const OBRotor *>(rotor)->GetRotAtoms();
            for (int coordinate_offset : rotating_atoms) {
                int atom_index = coordinate_offset / 3 + 1;
                entry.rotating_atom_indices.push_back(atom_index);
                entry.rotating_atom_name_mask.push_back(state->atom_roles[atom_index]);
            }
            state->schema.push_back(entry);
        }
        rotor = state->rotor_list.NextRotor(iterator);
    }
    return state;
}

void TwoClassEvaluator::validateSchemas(const ClassUnitState &cyp,
                                        const ClassUnitState &mep) const {
    if (cyp.schema.size() != mep.schema.size())
        throw runtime_error("CYP/MEP rotor schema mismatch: retained rotor counts differ");
    if (cyp.schema.size() != 4)
        throw runtime_error("Two-class evaluator requires exactly four retained rotors per class");
    for (size_t i = 0; i < cyp.schema.size(); ++i) {
        if (cyp.schema[i].central_atom_roles != mep.schema[i].central_atom_roles)
            throw runtime_error(schemaMismatch(i, "central atom roles differ"));
        if (cyp.schema[i].bond_order != mep.schema[i].bond_order)
            throw runtime_error(schemaMismatch(i, "central bond orders differ"));
        if (cyp.schema[i].quartet_roles != mep.schema[i].quartet_roles)
            throw runtime_error(schemaMismatch(i, "complete quartet roles differ"));
        if (cyp.schema[i].rotating_atom_name_mask != mep.schema[i].rotating_atom_name_mask)
            throw runtime_error(schemaMismatch(i, "rotating-side atom-name masks differ"));
    }
}

vector<double> TwoClassEvaluator::applyAngles(ClassUnitState &state,
                                               const vector<double> &angles) const {
    if (angles.size() != state.retained_rotors.size()) {
        ostringstream message;
        message << state.label << " angle vector has " << angles.size()
                << " values; expected " << state.retained_rotors.size();
        throw runtime_error(message.str());
    }
    double *coordinates = state.molecule.GetCoordinates();
    for (size_t i = 0; i < angles.size(); ++i)
        state.retained_rotors[i]->SetToAngle(coordinates, angles[i] * DEG_TO_RAD);
    return measuredAngles(state);
}

vector<double> TwoClassEvaluator::measuredAngles(const ClassUnitState &state) const {
    double *coordinates = const_cast<OBMol &>(state.molecule).GetCoordinates();
    vector<double> measured;
    for (auto rotor : state.retained_rotors)
        measured.push_back(rotor->CalcTorsion(coordinates) / DEG_TO_RAD);
    return measured;
}

double TwoClassEvaluator::closureDistance(const ClassUnitState &state) {
    vector3 head = state.molecule.GetAtom(state.closure_endpoints[0])->GetVector();
    vector3 tail = state.molecule.GetAtom(state.closure_endpoints[1])->GetVector();
    auto global_rotation = helical_params_.getGlobalRotationMatrix(false, false);
    auto global_translation = helical_params_.getGlobalTranslationVec(false, false);
    tail *= global_rotation;
    tail += global_translation;
    head *= global_rotation;
    head += global_translation;
    tail *= helical_params_.getStepRotationMatrix(1, false, false);
    tail += helical_params_.getStepTranslationVec(1, false, false);
    return sqrt(head.distSq(tail));
}

TwoClassEvaluationResult TwoClassEvaluator::evaluate(const vector<double> &cyp_angles,
                                                     const vector<double> &mep_angles,
                                                     bool include_all_seam_geometry,
                                                     bool include_seam_geometry_if_closure_passes) {
    auto cyp = makeClassUnit("CYP", cyp_base_);
    auto mep = makeClassUnit("MEP", mep_base_);
    validateSchemas(*cyp, *mep);

    TwoClassEvaluationResult result;
    result.requested_cyp_angles = cyp_angles;
    result.requested_mep_angles = mep_angles;
    result.measured_cyp_angles = applyAngles(*cyp, cyp_angles);
    result.measured_mep_angles = applyAngles(*mep, mep_angles);
    result.cyp_closure_distance = closureDistance(*cyp);
    result.mep_closure_distance = closureDistance(*mep);
    result.cyp_rotor_schema = cyp->schema;
    result.mep_rotor_schema = mep->schema;
    result.rotor_schemas_correspond = true;
    result.coordinate_buffers_distinct =
        cyp->molecule.GetCoordinates() != mep->molecule.GetCoordinates();
    result.cyp_base_unit_atom_count = cyp->molecule.NumAtoms();
    result.mep_base_unit_atom_count = mep->molecule.NumAtoms();
    result.cyp_closure_endpoints = cyp->closure_endpoints;
    result.mep_closure_endpoints = mep->closure_endpoints;

    auto backbone_range = cyp->base_unit.getBackboneIndexRange();
    array<unsigned, 2> chain_range{{static_cast<unsigned>(backbone_range[0]),
                                    static_cast<unsigned>(backbone_range[1])}};
    bool evaluate_seam_geometry = include_all_seam_geometry ||
        (include_seam_geometry_if_closure_passes &&
         result.cyp_closure_distance <= runtime_params_.max_distance &&
         result.mep_closure_distance <= runtime_params_.max_distance);
    Chain two_class_chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type,
                          chain_range, runtime_params_.is_hexad, runtime_params_.build_strand,
                          runtime_params_.strand_orientation,
                          runtime_params_.glycosidic_bond_distance, evaluate_seam_geometry);
    result.two_class_energy = two_class_chain.generateTwoClassConformerData(
        cyp->molecule.GetCoordinates(), mep->molecule.GetCoordinates(), helical_params_,
        nullptr, evaluate_seam_geometry);

    // Exercise the unmodified legacy single-buffer path deterministically for
    // regression comparison. It intentionally sends the CYP coordinate buffer
    // to all six strands, exactly as ConformationSearch does.
    Chain legacy_chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type,
                       chain_range, runtime_params_.is_hexad, runtime_params_.build_strand,
                       runtime_params_.strand_orientation,
                       runtime_params_.glycosidic_bond_distance);
    vector<double> unbounded_filters(5, numeric_limits<double>::infinity());
    result.legacy_shared_coordinate_reference = legacy_chain.generateConformerData(
        cyp->molecule.GetCoordinates(), helical_params_, unbounded_filters);
    return result;
}

string TwoClassEvaluator::acceptanceFailureStage(double cyp_closure, double mep_closure,
                                                  const TwoClassEnergyData *energy) const {
    if (!isfinite(cyp_closure) || cyp_closure > runtime_params_.max_distance)
        return "CYP_closure";
    if (!isfinite(mep_closure) || mep_closure > runtime_params_.max_distance)
        return "MEP_closure";
    if (!energy)
        return "none";
    if (!energy->cyp_bond_available || !isfinite(energy->cyp_bond_energy))
        return "CYP_bond_unavailable";
    if (energy->cyp_bond_energy > runtime_params_.energy_filter[0])
        return "CYP_bond";
    if (!energy->mep_bond_available || !isfinite(energy->mep_bond_energy))
        return "MEP_bond_unavailable";
    if (energy->mep_bond_energy > runtime_params_.energy_filter[0])
        return "MEP_bond";
    if (!energy->cyp_angle_available || !isfinite(energy->cyp_angle_energy))
        return "CYP_angle_unavailable";
    if (energy->cyp_angle_energy > runtime_params_.energy_filter[1])
        return "CYP_angle";
    if (!energy->mep_angle_available || !isfinite(energy->mep_angle_energy))
        return "MEP_angle_unavailable";
    if (energy->mep_angle_energy > runtime_params_.energy_filter[1])
        return "MEP_angle";
    if (!energy->torsion_available || !isfinite(energy->torsion_energy))
        return "torsion_unavailable";
    if (energy->torsion_energy > runtime_params_.energy_filter[2])
        return "torsion";
    if (!energy->vdw_available)
        return "VDW_unavailable";
    if (isnan(energy->vdw_energy))
        return "VDW_nan";
    if (energy->vdw_energy > runtime_params_.energy_filter[3])
        return "VDW";
    if (!energy->total_available)
        return "total_unavailable";
    if (isnan(energy->total_energy))
        return "total_nan";
    if (energy->total_energy > runtime_params_.energy_filter[4])
        return "total";
    return "none";
}

void TwoClassEvaluator::writeAcceptedCandidate(TwoClassAcceptedCandidate &candidate,
                                                const string &output_prefix) const {
    if (output_prefix.empty())
        return;
    ostringstream path;
    path << output_prefix << "_" << candidate.proposal_index << ".pdb";
    ofstream stream(path.str().c_str());
    if (!stream)
        throw runtime_error("Cannot open two-class candidate output: " + path.str());
    OBConversion conversion;
    if (!conversion.SetOutFormat("PDB"))
        throw runtime_error("Cannot initialize PDB output for two-class candidate");
    candidate.energy.molecule.SetTitle(path.str().c_str());
    conversion.SetOutStream(&stream);
    if (!conversion.Write(&candidate.energy.molecule))
        throw runtime_error("Cannot write two-class candidate output: " + path.str());
    candidate.pdb_path = path.str();
}

void TwoClassEvaluator::captureLedgerCandidate(
    TwoClassMonteCarloResult &result, uint64_t proposal_index, bool initial_seed,
    const vector<double> &requested_cyp, const vector<double> &requested_mep,
    const vector<double> &measured_cyp, const vector<double> &measured_mep,
    double cyp_closure, double mep_closure, const TwoClassEnergyData &energy,
    const string &failure_stage) const {
    if (!result.ledger_capture_enabled)
        return;
    TwoClassLedgerCandidate candidate;
    candidate.proposal_index = proposal_index;
    candidate.candidate_sequence_number = result.ledger_candidates.size() + 1;
    candidate.initial_seed = initial_seed;
    candidate.requested_cyp_angles = requested_cyp;
    candidate.requested_mep_angles = requested_mep;
    candidate.measured_cyp_angles = measured_cyp;
    candidate.measured_mep_angles = measured_mep;
    candidate.cyp_closure_distance = cyp_closure;
    candidate.mep_closure_distance = mep_closure;
    // Copy only scalar observations. In particular, do not retain or copy the
    // full six-strand molecule merely to serialize the ledger.
    candidate.energy.cyp_bond_energy = energy.cyp_bond_energy;
    candidate.energy.mep_bond_energy = energy.mep_bond_energy;
    candidate.energy.cyp_angle_energy = energy.cyp_angle_energy;
    candidate.energy.mep_angle_energy = energy.mep_angle_energy;
    candidate.energy.maximum_class_bond_energy = energy.maximum_class_bond_energy;
    candidate.energy.maximum_class_angle_energy = energy.maximum_class_angle_energy;
    candidate.energy.torsion_energy = energy.torsion_energy;
    candidate.energy.vdw_energy = energy.vdw_energy;
    candidate.energy.total_energy = energy.total_energy;
    candidate.energy.cyp_bond_available = energy.cyp_bond_available;
    candidate.energy.mep_bond_available = energy.mep_bond_available;
    candidate.energy.cyp_angle_available = energy.cyp_angle_available;
    candidate.energy.mep_angle_available = energy.mep_angle_available;
    candidate.energy.torsion_available = energy.torsion_available;
    candidate.energy.vdw_available = energy.vdw_available;
    candidate.energy.total_available = energy.total_available;
    candidate.periodic_seam_geometry = energy.periodic_seam_geometry;
    candidate.first_failure_stage = failure_stage;
    candidate.accepted = failure_stage == "none";
    result.ledger_candidates.push_back(candidate);
}

TwoClassMonteCarloResult TwoClassEvaluator::runMonteCarlo(
    const vector<double> &initial_cyp_angles,
    const vector<double> &initial_mep_angles,
    const string &output_prefix,
    bool capture_ledger,
    bool include_all_seam_geometry,
    bool capture_ledger_seam_geometry) {
    if (runtime_params_.energy_filter.size() != 5)
        throw runtime_error("Two-class Monte Carlo requires exactly five energy thresholds");
    if (!(runtime_params_.monte_carlo_temperature > 0.0))
        throw runtime_error("Two-class Monte Carlo temperature must be positive");

    auto wall_start = chrono::steady_clock::now();
    TwoClassMonteCarloResult result;
    result.ledger_capture_enabled = capture_ledger;
    result.initial_evaluation = evaluate(
        initial_cyp_angles, initial_mep_angles,
        include_all_seam_geometry,
        capture_ledger && capture_ledger_seam_geometry);
    result.initial_first_failure_stage = acceptanceFailureStage(
        result.initial_evaluation.cyp_closure_distance,
        result.initial_evaluation.mep_closure_distance,
        &result.initial_evaluation.two_class_energy);
    result.initial_accepted = result.initial_first_failure_stage == "none";
    if (result.initial_evaluation.cyp_closure_distance <= runtime_params_.max_distance &&
        result.initial_evaluation.mep_closure_distance <= runtime_params_.max_distance) {
        captureLedgerCandidate(
            result, 0, true, initial_cyp_angles, initial_mep_angles,
            result.initial_evaluation.measured_cyp_angles,
            result.initial_evaluation.measured_mep_angles,
            result.initial_evaluation.cyp_closure_distance,
            result.initial_evaluation.mep_closure_distance,
            result.initial_evaluation.two_class_energy,
            result.initial_first_failure_stage);
    }
    if (runtime_params_.num_steps == 0) {
        result.runtime_seconds = chrono::duration<double>(
            chrono::steady_clock::now() - wall_start).count();
        return result;
    }

    auto cyp = makeClassUnit("CYP", cyp_base_);
    auto mep = makeClassUnit("MEP", mep_base_);
    validateSchemas(*cyp, *mep);
    vector<double> current_cyp = initial_cyp_angles;
    vector<double> current_mep = initial_mep_angles;
    applyAngles(*cyp, current_cyp);
    applyAngles(*mep, current_mep);

    auto backbone_range = cyp->base_unit.getBackboneIndexRange();
    array<unsigned, 2> chain_range{{static_cast<unsigned>(backbone_range[0]),
                                    static_cast<unsigned>(backbone_range[1])}};
    Chain chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type,
                chain_range, runtime_params_.is_hexad, runtime_params_.build_strand,
                runtime_params_.strand_orientation,
                runtime_params_.glycosidic_bond_distance,
                include_all_seam_geometry ||
                    (capture_ledger && capture_ledger_seam_geometry));

    double current_cyp_closure = closureDistance(*cyp);
    double current_mep_closure = closureDistance(*mep);
    double best_distance = max(current_cyp_closure, current_mep_closure);
    mt19937_64 rng(runtime_params_.seed);
    uniform_real_distribution<double> angle_distribution(0.0, 2.0 * M_PI);
    uniform_real_distribution<double> unit_distribution(0.0, 1.0);
    vector<int> component_indices(8);
    iota(component_indices.begin(), component_indices.end(), 0);
    const double force_constant = 300.0;
    const double kT = runtime_params_.monte_carlo_temperature * 0.0019872041;

    for (size_t search_index = 0; search_index < runtime_params_.num_steps; ++search_index) {
        vector<double> old_cyp_coordinates(cyp->molecule.GetCoordinates(),
                                           cyp->molecule.GetCoordinates() + cyp->molecule.NumAtoms() * 3);
        vector<double> old_mep_coordinates(mep->molecule.GetCoordinates(),
                                           mep->molecule.GetCoordinates() + mep->molecule.NumAtoms() * 3);
        vector<double> old_cyp = current_cyp;
        vector<double> old_mep = current_mep;
        double previous_distance = best_distance;

        iota(component_indices.begin(), component_indices.end(), 0);
        shuffle(component_indices.begin(), component_indices.end(), rng);
        vector<int> changed{component_indices[0], component_indices[1]};
        vector<string> changed_labels;
        for (int component : changed) {
            const bool is_cyp = component < 4;
            const int rotor_index = is_cyp ? component : component - 4;
            double angle = angle_distribution(rng);
            if (is_cyp) {
                cyp->retained_rotors[rotor_index]->SetToAngle(cyp->molecule.GetCoordinates(), angle);
                current_cyp[rotor_index] = angle / DEG_TO_RAD;
                result.cyp_rotor_proposal_counts[rotor_index]++;
                changed_labels.push_back("CYP:" + to_string(rotor_index + 1));
            } else {
                mep->retained_rotors[rotor_index]->SetToAngle(mep->molecule.GetCoordinates(), angle);
                current_mep[rotor_index] = angle / DEG_TO_RAD;
                result.mep_rotor_proposal_counts[rotor_index]++;
                changed_labels.push_back("MEP:" + to_string(rotor_index + 1));
            }
        }

        vector<double> measured_cyp = measuredAngles(*cyp);
        vector<double> measured_mep = measuredAngles(*mep);
        double proposed_cyp_closure = closureDistance(*cyp);
        double proposed_mep_closure = closureDistance(*mep);
        double proposed_distance = max(proposed_cyp_closure, proposed_mep_closure);
        bool transition_accepted = false;
        double transition_probability = numeric_limits<double>::quiet_NaN();
        double sampled_random = numeric_limits<double>::quiet_NaN();
        if (proposed_distance < best_distance || proposed_distance < 1.0) {
            transition_accepted = true;
        } else {
            transition_probability = exp(
                -force_constant * pow(proposed_distance - best_distance, 2) / kT);
            sampled_random = unit_distribution(rng);
            transition_accepted = sampled_random < transition_probability;
        }

        result.proposals++;
        TwoClassProposalDiagnostic diagnostic;
        diagnostic.proposal_index = result.proposals;
        diagnostic.changed_components = changed_labels;
        diagnostic.requested_cyp_angles = current_cyp;
        diagnostic.requested_mep_angles = current_mep;
        diagnostic.measured_cyp_angles = measured_cyp;
        diagnostic.measured_mep_angles = measured_mep;
        diagnostic.cyp_closure_distance = proposed_cyp_closure;
        diagnostic.mep_closure_distance = proposed_mep_closure;
        diagnostic.maximum_closure_distance = proposed_distance;
        diagnostic.previous_maximum_closure_distance = previous_distance;
        diagnostic.transition_probability = transition_probability;
        diagnostic.sampled_random = sampled_random;
        diagnostic.transition_accepted = transition_accepted;

        string failure_stage;
        if (!transition_accepted) {
            memcpy(cyp->molecule.GetCoordinates(), old_cyp_coordinates.data(),
                   old_cyp_coordinates.size() * sizeof(double));
            memcpy(mep->molecule.GetCoordinates(), old_mep_coordinates.data(),
                   old_mep_coordinates.size() * sizeof(double));
            current_cyp = old_cyp;
            current_mep = old_mep;
            diagnostic.rollback = true;
            diagnostic.rollback_exact =
                memcmp(cyp->molecule.GetCoordinates(), old_cyp_coordinates.data(),
                       old_cyp_coordinates.size() * sizeof(double)) == 0 &&
                memcmp(mep->molecule.GetCoordinates(), old_mep_coordinates.data(),
                       old_mep_coordinates.size() * sizeof(double)) == 0 &&
                current_cyp == old_cyp && current_mep == old_mep;
            result.rollback_count++;
            result.cyp_coordinate_rollback_count++;
            result.mep_coordinate_rollback_count++;
            if (diagnostic.rollback_exact)
                result.exact_rollback_count++;
            failure_stage = "distance_transition";
        } else {
            best_distance = proposed_distance;
            current_cyp_closure = proposed_cyp_closure;
            current_mep_closure = proposed_mep_closure;
            failure_stage = acceptanceFailureStage(current_cyp_closure,
                                                   current_mep_closure, nullptr);
            if (failure_stage == "none") {
                TwoClassEnergyData energy = chain.generateTwoClassConformerData(
                    cyp->molecule.GetCoordinates(), mep->molecule.GetCoordinates(),
                    helical_params_, &runtime_params_.energy_filter);
                failure_stage = acceptanceFailureStage(current_cyp_closure,
                                                       current_mep_closure, &energy);
                if ((failure_stage == "none" && include_all_seam_geometry) ||
                    (capture_ledger && capture_ledger_seam_geometry))
                    energy.periodic_seam_geometry = chain.evaluatePeriodicSeamGeometry();
                captureLedgerCandidate(
                    result, result.proposals, false, current_cyp, current_mep,
                    measured_cyp, measured_mep, current_cyp_closure,
                    current_mep_closure, energy, failure_stage);
                if (failure_stage == "none") {
                    TwoClassAcceptedCandidate candidate;
                    candidate.proposal_index = result.proposals;
                    candidate.requested_cyp_angles = current_cyp;
                    candidate.requested_mep_angles = current_mep;
                    candidate.measured_cyp_angles = measured_cyp;
                    candidate.measured_mep_angles = measured_mep;
                    candidate.cyp_closure_distance = current_cyp_closure;
                    candidate.mep_closure_distance = current_mep_closure;
                    candidate.maximum_closure_distance = best_distance;
                    candidate.energy = energy;
                    writeAcceptedCandidate(candidate, output_prefix);
                    result.accepted_candidates.push_back(candidate);
                }
            }
        }
        diagnostic.first_failure_stage = failure_stage;
        result.first_failure_counts[failure_stage]++;
        if (result.proposal_trace.size() < 100)
            result.proposal_trace.push_back(diagnostic);
        if (runtime_params_.num_candidates > 0 &&
            result.accepted_candidates.size() >= runtime_params_.num_candidates)
            break;
    }

    result.runtime_seconds = chrono::duration<double>(
        chrono::steady_clock::now() - wall_start).count();
    return result;
}
