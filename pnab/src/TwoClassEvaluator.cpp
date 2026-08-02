/**@file
 * @brief Deterministic two-class CYP/MEP conformer evaluation.
 */

#include "TwoClassEvaluator.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <sstream>
#include <stdexcept>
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
                                                     const vector<double> &mep_angles) {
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
    Chain two_class_chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type,
                          chain_range, runtime_params_.is_hexad, runtime_params_.build_strand,
                          runtime_params_.strand_orientation,
                          runtime_params_.glycosidic_bond_distance);
    result.two_class_energy = two_class_chain.generateTwoClassConformerData(
        cyp->molecule.GetCoordinates(), mep->molecule.GetCoordinates(), helical_params_);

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
