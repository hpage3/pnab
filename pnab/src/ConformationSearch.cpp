/**@file
 * @brief A file for defining various search algorithm functions
 */

#include <iomanip>
#include <set>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <limits>
#include <sstream>
#include <pybind11/pybind11.h>
#include "ConformationSearch.h"

namespace py = pybind11;
using namespace PNAB;
using namespace std;
using namespace OpenBabel;

namespace {
string timestampNow() {
    time_t now = time(nullptr);
    tm value;
#ifdef _WIN32
    gmtime_s(&value, &now);
#else
    gmtime_r(&now, &value);
#endif
    ostringstream stream;
    stream << put_time(&value, "%Y-%m-%dT%H:%M:%SZ");
    return stream.str();
}

string jsonEscape(const string &value) {
    ostringstream stream;
    for (char c : value) {
        switch (c) {
            case '"': stream << "\\\""; break;
            case '\\': stream << "\\\\"; break;
            case '\b': stream << "\\b"; break;
            case '\f': stream << "\\f"; break;
            case '\n': stream << "\\n"; break;
            case '\r': stream << "\\r"; break;
            case '\t': stream << "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20)
                    stream << "\\u" << hex << setw(4) << setfill('0') << int(c) << dec;
                else
                    stream << c;
        }
    }
    return stream.str();
}

string rejectionStageName(RejectionStage stage) {
    switch (stage) {
        case RejectionStage::distance_transition: return "distance_transition";
        case RejectionStage::distance: return "distance";
        case RejectionStage::duplicate: return "duplicate";
        case RejectionStage::bond: return "bond";
        case RejectionStage::angle: return "angle";
        case RejectionStage::torsion: return "torsion";
        case RejectionStage::vdw: return "vdw";
        case RejectionStage::vdw_nan: return "vdw_nan";
        case RejectionStage::total: return "total";
        case RejectionStage::total_nan: return "total_nan";
        default: return "none";
    }
}

void jsonNumber(ostream &stream, double value) {
    if (isfinite(value))
        stream << setprecision(17) << value;
    else
        stream << "null";
}

template<typename T>
void jsonArray(ostream &stream, const vector<T> &values) {
    stream << "[";
    for (size_t i = 0; i < values.size(); ++i) {
        if (i)
            stream << ",";
        stream << values[i];
    }
    stream << "]";
}

string stableDistributionChecksum(const vector<double> &intervals, const vector<double> &weights) {
    uint64_t hash = 1469598103934665603ULL;
    ostringstream serialized;
    serialized << setprecision(17);
    for (double value : intervals)
        serialized << value << ",";
    serialized << "|";
    for (double value : weights)
        serialized << value << ",";
    for (unsigned char c : serialized.str()) {
        hash ^= c;
        hash *= 1099511628211ULL;
    }
    ostringstream result;
    result << hex << setw(16) << setfill('0') << hash;
    return result.str();
}
}

ConformationSearch::ConformationSearch(RuntimeParameters &runtime_params, Backbone &backbone,
                                       HelicalParameters &helical_params, Bases bases, string prefix, bool verbose) {

    // Set parameters
    runtime_params_ = runtime_params;
    backbone_ = backbone;
    helical_params_ = helical_params;
    bases_ = bases;
    prefix_ = prefix;
    verbose_ = verbose;

    // Update the names of the bases in the strand
    for (auto &v : runtime_params_.strand)
        transform(v.begin(), v.end(), v.begin(), ::tolower);
    // Get the first base in the strand for the test nucleotide
    auto name = runtime_params_.strand[0];
    transform(name.begin(), name.end(), name.begin(), ::tolower);
    auto base_a = bases.getBaseFromName(name);

    // Random number seed
    rng_.seed(runtime_params.seed);

    // Get the required translations and rotations
    step_rot_ = helical_params_.getStepRotationMatrix(1, false, false);
    glbl_rot_ = helical_params_.getGlobalRotationMatrix(false, false);
    step_translate_ = helical_params_.getStepTranslationVec(1, false, false);
    glbl_translate_ = helical_params_.getGlobalTranslationVec(false, false);

    // Get a base unit
    unit = BaseUnit(base_a, backbone_, runtime_params_.glycosidic_bond_distance);
    auto range = unit.getBackboneIndexRange();
    backbone_range_ = {static_cast<unsigned >(range[0]), static_cast<unsigned >(range[1])};
    bu_a_mol = unit.getMol();
    auto bu_a_head_tail = unit.getBackboneLinkers();
    head = static_cast<unsigned>(bu_a_head_tail[0]);
    tail = static_cast<unsigned>(bu_a_head_tail[1]);
    auto fixed_bonds = unit.getFixedBonds();
    coords = bu_a_mol.GetCoordinates();
    monomer_num_coords_ = bu_a_mol.NumAtoms() * 3;

    // Setup the rotor list
    OBBitVec fix_bonds(backbone_.getMolecule().NumAtoms());
    // fix the base atoms
    auto base_indices = unit.getBaseIndexRange();
    for (unsigned i = static_cast<unsigned>(base_indices[0]); i <= base_indices[1]; ++i)
        fix_bonds.SetBitOn(i);

    rl.Setup(bu_a_mol);
    rl.SetFixAtoms(fix_bonds);
    rl.SetRotAtomsByFix(bu_a_mol);

    // store all rotors in a vector
    OBRotorIterator ri;
    OBRotor *r = rl.BeginRotor(ri);
    while(r) {
        bool save = true;
        unsigned a1 = r->GetDihedralAtoms()[1];
        unsigned a2 = r->GetDihedralAtoms()[2];
        // If the dihedral angle is fixed, do not add it to the rotor list
        for (auto f: fixed_bonds) {
            if ((a1 == f[0] && a2 == f[1]) || (a1 == f[1] && a2 == f[0])) {
                save = false;
            }
        }

        // Also fix the dihedral if it is in the base
        if ((a1 < base_indices[1] && a2 < base_indices[1])) {
            save = false;
        }

        if (save)
            rotor_vector.push_back(r);

        r = rl.NextRotor(ri);
    }

    // Header
    std::string header = "# Prefix, Conformer Index, Distance (Angstroms), Bond Energy (kcal/mol), Angle Energy (kcal/mol), "
                         "Torsion Energy (kcal/mol/nucleotide), Van der Waals Energy (kcal/mol/nucleotide), "
                         "Total Energy (kcal/mol/nucleotide)";
    for (int i=0; i < rotor_vector.size(); i++) {
        header += ", Dihedral " + to_string(i+1) + " (degrees)";
    }

    output_string += header + "\n";
}

std::string ConformationSearch::run() {
    diagnostics_active_ = runtime_params_.diagnostics || runtime_params_.diagnostics_trace;
    if (diagnostics_active_) {
        diagnostics_ = SearchDiagnostics();
        diagnostics_.weighting_temperature = runtime_params_.weighting_temperature;
        diagnostics_.mc_rotor_change_counts.assign(rotor_vector.size(), 0);
        diagnostics_wall_start_ = chrono::steady_clock::now();
        diagnostics_start_timestamp_ = timestampNow();
    }

    // Choose search algorithm
    string search = runtime_params_.search_algorithm;
    transform(search.begin(), search.end(), search.begin(), ::tolower);

    if(search.find("weighted random search") != std::string::npos)
        ConformationSearch::RandomSearch(true);

    else if (search.find("random search") != std::string::npos)
        ConformationSearch::RandomSearch(false);

    else if (search.find("systematic search") != std::string::npos)
        ConformationSearch::SystematicSearch();

    else if (search.find("weighted monte carlo search") != std::string::npos)
        ConformationSearch::MonteCarloSearch(true);

    else if (search.find("monte carlo search") != std::string::npos)
        ConformationSearch::MonteCarloSearch(false);

    else if (search.find("genetic algorithm search") != std::string::npos)
        ConformationSearch::GeneticAlgorithmSearch();

    else {
        throw std::runtime_error(search + " is unrecognized search algorithm");
    }

    if (diagnostics_active_) {
        diagnostics_.wall_seconds =
            chrono::duration<double>(chrono::steady_clock::now() - diagnostics_wall_start_).count();
        diagnostics_finish_timestamp_ = timestampNow();
        writeDiagnostics();
    }

    // return the CSV output string
    return output_string;
}

SearchDiagnostics* ConformationSearch::diagnosticsData() {
    return diagnostics_active_ ? &diagnostics_ : nullptr;
}

void ConformationSearch::setRotorAngle(OBRotor *rotor, double angle) {
    if (!diagnostics_active_) {
        rotor->SetToAngle(coords, angle);
        return;
    }
    auto start = chrono::steady_clock::now();
    try {
        rotor->SetToAngle(coords, angle);
    } catch (...) {
        diagnostics_.coordinate_update_failures++;
        diagnostics_.rotor_coordinate_update_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - start).count();
        throw;
    }
    diagnostics_.rotor_coordinate_update_seconds +=
        chrono::duration<double>(chrono::steady_clock::now() - start).count();
}

double ConformationSearch::timedMeasureDistance() {
    if (!diagnostics_active_)
        return measureDistance(coords, head, tail);
    auto start = chrono::steady_clock::now();
    double distance = measureDistance(coords, head, tail);
    diagnostics_.closure_distance_seconds +=
        chrono::duration<double>(chrono::steady_clock::now() - start).count();
    diagnostics_.closure_distance_evaluations++;
    diagnostics_.closure_distance_minimum = min(diagnostics_.closure_distance_minimum, distance);
    diagnostics_.closure_distance_sum += distance;
    size_t bin = static_cast<size_t>(max(0.0, floor(distance * 10.0)));
    diagnostics_.closure_distance_histogram[min<size_t>(bin, 100)]++;
    return distance;
}

vector<double> ConformationSearch::currentTorsions() {
    vector<double> values;
    values.reserve(rotor_vector.size());
    for (auto rotor : rotor_vector)
        values.push_back(rotor->CalcTorsion(coords));
    return values;
}

ProposalTrace* ConformationSearch::beginProposal(const vector<double> &torsions,
                                                 const vector<int> &changed_rotors,
                                                 const string &operation) {
    if (!diagnostics_active_)
        return nullptr;
    diagnostics_.proposals++;
    diagnostics_.torsion_vectors_proposed++;
    if (!runtime_params_.diagnostics_trace || diagnostics_.trace.size() >= 100)
        return nullptr;
    ProposalTrace trace;
    trace.proposal_index = diagnostics_.proposals;
    trace.torsions = torsions;
    trace.changed_rotors = changed_rotors;
    trace.operation = operation;
    diagnostics_.trace.push_back(trace);
    return &diagnostics_.trace.back();
}

void ConformationSearch::finishTrace(ProposalTrace *trace, double distance,
                                     const ConformerData *data) {
    if (!trace)
        return;
    trace->closure_distance = distance;
    if (!data)
        return;
    trace->bond_energy = data->bondE;
    trace->angle_energy = data->angleE;
    trace->torsion_energy = data->torsionE;
    trace->vdw_energy = data->VDWE;
    trace->total_energy = data->total_energy;
    trace->accepted = data->accepted;
    trace->rejection_stage = data->rejection_stage;
}

void ConformationSearch::timeAcceptedOutput(ConformerData &data) {
    if (!diagnostics_active_) {
        reportData(data);
        return;
    }
    auto start = chrono::steady_clock::now();
    reportData(data);
    diagnostics_.accepted_output_seconds +=
        chrono::duration<double>(chrono::steady_clock::now() - start).count();
    diagnostics_.accepted++;
}


void ConformationSearch::GeneticAlgorithmSearch() {
    // Genetic algorithm search

    // Setup chain
    Chain chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type, backbone_range_,
                runtime_params_.is_hexad, runtime_params_.build_strand, runtime_params_.strand_orientation,
                runtime_params_.glycosidic_bond_distance);

    // Set the search size; the number of generations in the genetic algorithm search
    size_t search_size = runtime_params_.num_steps;

    // Use uniform probability between 0 and 2 pi for the dihedral angles 
    uniform_real_distribution<double> dist = uniform_real_distribution<double>(0, 2 * M_PI);
    // Use uniform probability between 0 and 1 for the use in the crossover and mutation 
    uniform_real_distribution<double> dist2 = uniform_real_distribution<double>(0, 1);
    uniform_int_distribution<int> selection(0, rotor_vector.size() - 1);

    // Genetic algorithm parameters
    int numConformers = runtime_params_.population_size; // Population size
    int elites = 0; // Number of intact survivors; Not used now. Set to zero 
    double mutation_rate = runtime_params_.mutation_rate; // Mutation rate; large values prevent from getting stuck
    double crossover_rate = runtime_params_.crossover_rate; // Mating rate
    vector<pair<double, vector<double>>> population; //(fitness (1/distance), vector of the torsional angles)

    // Initialize population with random dihedral angles
    for (int con=0; con < numConformers; con++ ) {
        vector<double> state;
        auto proposal_start = chrono::steady_clock::now();
        for (int i=0; i < rotor_vector.size(); i++) {
            // Set all the dihedral angles to random values
            state.push_back(dist(rng_));
        }
        if (diagnostics_active_)
            diagnostics_.proposal_generation_seconds +=
                chrono::duration<double>(chrono::steady_clock::now() - proposal_start).count();
        for (int i=0; i < rotor_vector.size(); i++) {
            auto r = rotor_vector[i];
            setRotorAngle(r, state[i]);
        }
        ProposalTrace *trace = beginProposal(state, {}, "ga_initial_population");
        if (trace) {
            trace->generation = -1;
            trace->child_index = con;
        }
        // Compute the fitness
        double cur_dist = timedMeasureDistance();
        if (diagnostics_active_)
            diagnostics_.ga_initial_population_evaluations++;
        finishTrace(trace, cur_dist);
        population.push_back(make_pair(1.0/cur_dist, state));
    }

    size_t save_index = 0; // Different index used to save pdb files
    vector<int> save_cur_dist; // Save distance to avoid processing identical conformers

    // Loop over the number of generations
    for (size_t search_index=0; search_index < search_size; search_index++) {

        if (PyErr_CheckSignals() != 0) {
            py::error_already_set();
            return;
        }

        // print progress roughly every 10%
        if (fmod(search_index, search_size/10) == 0 && verbose_) {
            printProgress(search_index, search_size);
        }

        // Sort population by fitness
        sort(population.begin(), population.end());
        vector<double> weights;
        for (int i=0; i < population.size(); i++) {
            // It seems rank-based weights are better in our case
            // Weighting based on the fitness value seems to be too strong
            weights.push_back(i + 1); // The weight is proportional to the rank
        }

        // Selection probability for choosing an individuals for crossover and mutation
        // Generate the index of the selected individual
        discrete_distribution<> selection_probability (weights.begin(), weights.end()); 

        // Vector to store new generation
        vector<pair<double, vector<double>>> new_generation;

        // Save some candidates for the next generation
        // Not implemented now
        //for(int i=0; i < elites; i++) {
        //    int r = selection_probability(rng_);
        //    new_generation.push_back(population[r]); 
        //}

        // Generate offsprings
        for (int i=0; i < (numConformers-elites)/2; i++) { // No survivors now

            auto proposal_start = chrono::steady_clock::now();
            // Select parents; allow self-mating
            int r1 = selection_probability(rng_);
            int r2 = selection_probability(rng_);
            if (diagnostics_active_ && r1 == r2)
                diagnostics_.ga_self_mating_events++;
            vector<double> parent1 = population[r1].second;
            vector<double> parent2 = population[r2].second;

            // Set the offsprings to be equal to the parents and then perform mating and mutation
            vector<vector<double>> offspring = {parent1, parent2};

            // Crossover
            // Get a random number
            double v = dist2(rng_);
            int crossover_locus = -1;
            if (v < crossover_rate) {
                // Exchange one dihedral angle for each offspring
                // Maybe a different choice for the mating procedure is preferred
                int index = selection(rng_)%offspring[0].size();
                crossover_locus = index;
                offspring[0][index] = parent2[index];
                offspring[1][index] = parent1[index];
                if (diagnostics_active_)
                    diagnostics_.ga_crossover_events++;
            }

            // Mutate
            // Get a random number
            v = dist2(rng_);
            int mutation_loci[2] = {-1, -1};
            if (v < mutation_rate) {
                // Select a random dihedral angle and change it
                // Maybe a different choice for the mutation procedure is preferred 
                int index1 = selection(rng_)%offspring[0].size();
                int index2 = selection(rng_)%offspring[1].size();
                mutation_loci[0] = index1;
                mutation_loci[1] = index2;
                offspring[0][index1] = dist(rng_);
                offspring[1][index2] = dist(rng_);
                if (diagnostics_active_)
                    diagnostics_.ga_mutation_events++;
            }
            if (diagnostics_active_)
                diagnostics_.proposal_generation_seconds +=
                    chrono::duration<double>(chrono::steady_clock::now() - proposal_start).count();

            // Compute fitness (inverse distance) and see if the two offsprings are good candidates
            for (int kid=0; kid< 2; kid++) {
                save_index++;
                // Set the coordinates to the new angles
                for (int j=0; j < offspring[kid].size(); j++) {
                    auto r = rotor_vector[j];
                    setRotorAngle(r, offspring[kid][j]);
                }
                ProposalTrace *trace = beginProposal(offspring[kid], {}, "ga_offspring");
                if (trace) {
                    trace->generation = search_index;
                    trace->child_index = kid;
                    trace->parent_rank_1 = r1;
                    trace->parent_rank_2 = r2;
                    trace->crossover_locus = crossover_locus;
                    trace->mutation_locus = mutation_loci[kid];
                }

                // Compute fitness
                double cur_dist = timedMeasureDistance();
                if (diagnostics_active_)
                    diagnostics_.ga_offspring_evaluations++;
                finishTrace(trace, cur_dist);
                new_generation.push_back(make_pair(1.0/cur_dist, offspring[kid]));

                // if accept, add to vector of coord_vec_
                if (cur_dist < runtime_params_.max_distance) {
                    if (diagnostics_active_)
                        diagnostics_.distance_gate_passed++;
                    // Do not process previously explored structures
                    // We cannot prevent getting identical structures. But we do not need to compute energies for it
                    // or save it again
                    auto duplicate_start = chrono::steady_clock::now();
                    bool is_duplicate =
                        find(save_cur_dist.begin(), save_cur_dist.end(), int(cur_dist*1e6)) != save_cur_dist.end();
                    if (diagnostics_active_)
                        diagnostics_.duplicate_checking_seconds +=
                            chrono::duration<double>(chrono::steady_clock::now() - duplicate_start).count();
                    if (is_duplicate) {
                        if (diagnostics_active_) {
                            diagnostics_.duplicate_skipped++;
                            diagnostics_.ga_duplicate_suppressions++;
                        }
                        if (trace)
                            trace->rejection_stage = RejectionStage::duplicate;
                        continue;
                    }
                    save_cur_dist.push_back(int(cur_dist*1e6));

                    // Generate chain and compute energies; check whether energies are less than thresholds
                    auto data = chain.generateConformerData(coords, helical_params_, runtime_params_.energy_filter,
                                                            diagnosticsData());
                    finishTrace(trace, cur_dist, &data);

                    if (data.accepted) {
                        // Save the candidate
                        data.monomer_coord = new double[monomer_num_coords_];
                        data.index = save_index;
                        data.distance = cur_dist;
                        memcpy(data.monomer_coord, coords, sizeof(double) * monomer_num_coords_);
                        timeAcceptedOutput(data);
                        delete[] data.monomer_coord;
                        if (number_of_candidates == runtime_params_.num_candidates)
                            return;
                    }
                } else {
                    if (trace)
                        trace->rejection_stage = RejectionStage::distance;
                }
            }
        }

        // Set the population to the new generation
        population = new_generation;
        if (diagnostics_active_) {
            diagnostics_.ga_generations_completed++;
            if (!population.empty()) {
                GAGenerationSummary summary;
                summary.generation = search_index;
                double sum_distance = 0.0;
                for (const auto &individual : population) {
                    double distance = 1.0 / individual.first;
                    summary.best_distance = min(summary.best_distance, distance);
                    sum_distance += distance;
                }
                summary.mean_distance = sum_distance / population.size();
                double squared_difference_sum = 0.0;
                for (const auto &individual : population) {
                    double difference = 1.0 / individual.first - summary.mean_distance;
                    squared_difference_sum += difference * difference;
                }
                summary.distance_variance = squared_difference_sum / population.size();
                diagnostics_.ga_generations.push_back(summary);
            }
        }

    }

    return;

}

void ConformationSearch::RandomSearch(bool weighted) {
    // Random search: weighted or uniform probability distribution

    // Setup chain
    Chain chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type, backbone_range_,
                runtime_params_.is_hexad, runtime_params_.build_strand, runtime_params_.strand_orientation,
                runtime_params_.glycosidic_bond_distance);

    // Set the search size;
    size_t search_size = runtime_params_.num_steps;

    // Inititalize two different probability distibutions
    // We will choose based on whether we want weighted or unweighted search
    uniform_real_distribution<double> dist;
    vector <std::piecewise_linear_distribution<double>> dist_vector;

    // Get probability distribution
    if (weighted) {
        // Get the weighted distibution for each dihedral angle
        dist_vector = WeightedDistributions();
    }

    else {
        // Use a uniform distribution
        dist = uniform_real_distribution<double>(0, 2 * M_PI);
    }

    // Loop over the number of iterations
    for (size_t search_index = 0; search_index < search_size; ++search_index) {

        if (PyErr_CheckSignals() != 0) {
            py::error_already_set();
            return;
        }

        // print progress roughly every 10%
        if (fmod(search_index, search_size/10) == 0 && verbose_) {
            printProgress(search_index, search_size);
        }

        // For random search, we rotate all dihedrals at every step 
        vector<double> proposed_angles;
        vector<int> changed_rotors;
        proposed_angles.reserve(rotor_vector.size());
        changed_rotors.reserve(rotor_vector.size());
        for (int i = 0; i < rotor_vector.size(); i++) {
            // pick the rotor
            auto r = rotor_vector[i];
            double angle;
            // Choose a random angle
            auto proposal_start = chrono::steady_clock::now();
            if (weighted) {
                angle = dist_vector[i](rng_);
            }
            else {
                angle = dist(rng_);
            }
            if (diagnostics_active_)
                diagnostics_.proposal_generation_seconds +=
                    chrono::duration<double>(chrono::steady_clock::now() - proposal_start).count();
            proposed_angles.push_back(angle);
            changed_rotors.push_back(i);
            // Set new angle
            setRotorAngle(r, angle);
        }
        ProposalTrace *trace = beginProposal(proposed_angles, changed_rotors,
                                             weighted ? "weighted_random" : "random");

        // measure distance
        double cur_dist = timedMeasureDistance();
        finishTrace(trace, cur_dist);

        // if accept, add to vector of coord_vec_
        if (cur_dist < runtime_params_.max_distance) {
            if (diagnostics_active_)
                diagnostics_.distance_gate_passed++;

            // Generate chain and compute energies; check whether energies are less than thresholds
            auto data = chain.generateConformerData(coords, helical_params_, runtime_params_.energy_filter,
                                                    diagnosticsData());
            finishTrace(trace, cur_dist, &data);

            if (data.accepted) {
                // Save the candidate
                data.monomer_coord = new double[monomer_num_coords_];
                data.index = search_index;
                data.distance = cur_dist;
                memcpy(data.monomer_coord, coords, sizeof(double) * monomer_num_coords_);
                timeAcceptedOutput(data);
                delete[] data.monomer_coord;
                if (number_of_candidates == runtime_params_.num_candidates)
                    return;
            }
        } else if (trace) {
            trace->rejection_stage = RejectionStage::distance;
        }
    }

    return;
}

void ConformationSearch::MonteCarloSearch(bool weighted) {
    // Monte Carlo search: weighted or uniform probability distribution

    // Setup chain
    Chain chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type, backbone_range_,
                runtime_params_.is_hexad, runtime_params_.build_strand, runtime_params_.strand_orientation,
                runtime_params_.glycosidic_bond_distance);

    // Set the search size;
    size_t search_size = runtime_params_.num_steps;

    // Inititalize two different probability distibutions
    // We will choose based on whether we want weighted or unweighted search
    uniform_real_distribution<double> dist;
    vector <std::piecewise_linear_distribution<double>> dist_vector;

    // Get probability distribution
    if (weighted) {
        // Get the weighted distibution for each dihedral angle
        dist_vector = WeightedDistributions();
    }

    else {
        // Use a uniform distribution
        dist = uniform_real_distribution<double>(0, 2 * M_PI);
    }

    // Set a uniform random distribution for the acceptance and rejection step
    uniform_real_distribution<double> one_zero_dist(0, 1);
    

    double k = 300; // kcal/mol/Angstroms^2; Bond stretching force constant
                    // P-O5' bond stretching contsant in CHARMM36 for ON2-P bond: 270 kcal/mol/Angstrom^2
                    // V(bond) = Kb(b-b0)^2
                    // This is a rough value to get us close to the accepted distance
    double kT = runtime_params_.monte_carlo_temperature * BOLTZMANN; // kbT in kcal/mol

    // Set the initial distance to infinity
    double best_dist = std::numeric_limits<double>::infinity();

    // Loop over the number of iterations
    for (size_t search_index = 0; search_index < search_size; ++search_index) {

        if (PyErr_CheckSignals() != 0) {
            py::error_already_set();
            return;
        }

        // print progress roughly every 10%
        if (fmod(search_index, search_size/10) == 0 && verbose_) {
            printProgress(search_index, search_size);
        }

        // In Monte Carlo search, we randomly pick two dihedrals and rotate them
        int n_rotations = 2;
        // Store the indices of the rotors
        vector<int> indices;
        for (int i=0; i < rotor_vector.size(); i++)
            indices.push_back(i); 

        // Randomly choose two indices
        auto proposal_start = chrono::steady_clock::now();
        shuffle(indices.begin(), indices.end(), rng_);
        vector<int> rotated_indices = {indices[0], indices[1]};
        if (diagnostics_active_) {
            diagnostics_.proposal_generation_seconds +=
                chrono::duration<double>(chrono::steady_clock::now() - proposal_start).count();
            diagnostics_.mc_attempted_transitions++;
            for (int index : rotated_indices)
                diagnostics_.mc_rotor_change_counts[index]++;
        }

        // Save the old angles and the rotated indices
        vector<double> old_angles;
        for (int i=0; i < n_rotations; i++) {
            // Pick the index
            int index = rotated_indices[i];
            
            // Get the rotor
            auto r = rotor_vector[index];

            // Save previous angle, in case the step is not good
            double old_angle = r->CalcTorsion(coords);
            old_angles.push_back(old_angle);

            // Choose a random angle
            double angle;
            proposal_start = chrono::steady_clock::now();
            if (weighted) {
                angle = dist_vector[index](rng_);
            }
            else {
                angle = dist(rng_);
            }
            if (diagnostics_active_)
                diagnostics_.proposal_generation_seconds +=
                    chrono::duration<double>(chrono::steady_clock::now() - proposal_start).count();
            // Set new angle
            setRotorAngle(r, angle);
        }
        vector<double> proposed_torsions =
            runtime_params_.diagnostics_trace ? currentTorsions() : vector<double>();
        ProposalTrace *trace = beginProposal(proposed_torsions, rotated_indices,
                                             weighted ? "weighted_monte_carlo" : "monte_carlo");
        // measure distance
        double previous_dist = best_dist;
        double cur_dist = timedMeasureDistance();
        finishTrace(trace, cur_dist);
        if (trace)
            trace->previous_distance = previous_dist;
        bool transition_accepted = false;
        double transition_probability = numeric_limits<double>::quiet_NaN();
        double sampled_random = numeric_limits<double>::quiet_NaN();
        // Accept step if the new distance is less than the previous distance
        // or the distance is less than 1.0 Angstroms. Minimizing the distance to 
        // zero is not the goal. Rather, it is just a trick to get us close to a 
        // reasonable bond length
        if (cur_dist < best_dist || cur_dist < 1.0) {
            best_dist = cur_dist;
            transition_accepted = true;
        }

        // If the new distance is larger than the previous distance,
        // accept step conditionally
        else {
            transition_probability = exp(-k*pow((cur_dist-best_dist), 2) / kT);
            sampled_random = one_zero_dist(rng_);
            if (sampled_random < transition_probability) {
                best_dist = cur_dist;
                transition_accepted = true;
            }
        }

        // If the step is not accepted, set the dihedral angle back to the previous state
        if (!transition_accepted) {
            if (diagnostics_active_)
                diagnostics_.distance_transition_rejected++;
            if (trace) {
                trace->transition_probability = transition_probability;
                trace->sampled_random = sampled_random;
                trace->rollback = true;
                trace->retained_state = false;
                trace->rejection_stage = RejectionStage::distance_transition;
            }
            for (int i=0; i < n_rotations; i++) {
                auto r = rotor_vector[rotated_indices[i]];
                setRotorAngle(r, old_angles[i]);
            }
            // Go to the next iteration
            continue;
        }
        if (diagnostics_active_)
            diagnostics_.distance_transition_accepted++;
        if (trace) {
            trace->transition_probability = transition_probability;
            trace->sampled_random = sampled_random;
            trace->retained_state = true;
        }

        // if accept, add to vector of coord_vec_
        if (cur_dist < runtime_params_.max_distance) {
            if (diagnostics_active_) {
                diagnostics_.distance_gate_passed++;
                diagnostics_.mc_final_distance_gate_passed++;
            }

            // Generate chain and compute energies; check whether energies are less than thresholds
            auto data = chain.generateConformerData(coords, helical_params_, runtime_params_.energy_filter,
                                                    diagnosticsData());
            finishTrace(trace, cur_dist, &data);

            if (data.accepted) {
                // Save the candidate
                data.monomer_coord = new double[monomer_num_coords_];
                data.index = search_index;
                data.distance = cur_dist;
                memcpy(data.monomer_coord, coords, sizeof(double) * monomer_num_coords_);
                timeAcceptedOutput(data);
                delete[] data.monomer_coord;
                if (number_of_candidates == runtime_params_.num_candidates)
                    return;
            }
        } else if (trace) {
            trace->rejection_stage = RejectionStage::distance;
        }
    }

    return;
}


std::vector <std::piecewise_linear_distribution<double>> ConformationSearch::WeightedDistributions() {
    // Compute the weighted distributions bases on the energies of the dihedral angles
    auto setup_start = chrono::steady_clock::now();

    // A vector to store the weighted distribution for each dihedral
    vector <std::piecewise_linear_distribution<double>> dist_vector;

    // The temperatue used in weighting the dihedral angles
    double kT = runtime_params_.weighting_temperature * BOLTZMANN; // kbT in kcal/mol

    // Set up rotor
    size_t rotor_index = 0;
    for (auto r: rotor_vector) {
        // For each dihedral angle, determine all atoms that are connected to the rotatable bond in the dihedral
        vector<int> v = r->GetDihedralAtoms();
        set<int> atoms = {v[1], v[2]};
        // Add neighbors of the first atom
        FOR_NBORS_OF_ATOM(nbr, bu_a_mol.GetAtom(v[1])) {
            if (nbr->GetIdx() == v[2])
                continue;
            atoms.insert(nbr->GetIdx());
        }
        // Add neighbors of the second atom
        FOR_NBORS_OF_ATOM(nbr2, bu_a_mol.GetAtom(v[2])) {
            if (nbr2->GetIdx() == v[1])
                continue;
            atoms.insert(nbr2->GetIdx());
        }

        // Setup constraints to ignore all atoms except those that are connected to the rotatable bond
        OBFFConstraints constraints;
        FOR_ATOMS_OF_MOL(a, bu_a_mol) {
            if (!(atoms.find(a->GetIdx()) != atoms.end()))
                constraints.AddIgnore(a->GetIdx());
        }
        // Setup force field
        OBForceField *pFF = PNAB::findForceField(runtime_params_.ff_type);
        if (!pFF) {
            throw std::runtime_error("Cannot find force field.");
        }
        // Check whether the energies are computed in kcal/mol
        bool isKCAL_ = pFF->GetUnit().find("kcal") != string::npos;

        // Scan the energy of the dihedral angle at 5 degrees step size.
        double step = 5.0*M_PI/180.0, torsion = 0.0, sum = 0.0;
        // The weighting factor and the intervals for each dihedral
        vector<double> factors, intervals;

        for (int i=0; i < int(2*M_PI/step)+1; i++) {
            // save borders of intervals
            intervals.push_back(torsion);
            // Set to the torsion
            r->SetToAngle(bu_a_mol.GetCoordinates(), torsion);

            // Setup the force field
            pFF->Setup(bu_a_mol);
            pFF->SetConstraints(constraints);

            // Compute torsional energy
            double torsionE = pFF->E_Torsion(false);
            if (!isKCAL_)
                torsionE *= KJ_TO_KCAL;
            // Compute the Boltzmann factor at each angle and the Boltzmann sum
            double factor = exp(-1 * torsionE / kT);
            factors.push_back(factor);
            sum += factor;
            // Increase the torsion
            torsion += step;
        }


        // Compute the weights for each dihedral angle
        // Divide the Boltzmann factor of each dihedral angle by the Boltzmann sum
        vector<double> weights;
        for (auto f: factors) {
            weights.push_back(f/sum);
        }
        if (diagnostics_active_) {
            WeightedDistributionSummary summary;
            summary.rotor_index = rotor_index;
            summary.checksum = stableDistributionChecksum(intervals, weights);
            for (double weight : weights) {
                summary.minimum_weight = min(summary.minimum_weight, weight);
                summary.maximum_weight = max(summary.maximum_weight, weight);
            }
            diagnostics_.weighted_distributions.push_back(summary);
        }
        
        // Generate the distribution. Intervals are weighted based on the Boltzmann ratio.
        // Probabilities inside each interval are based on linear interpolation of the probabilities
        // at the border of the interval
        std::piecewise_linear_distribution<double> dist(intervals.begin(),intervals.end(),weights.begin());
        dist_vector.push_back(dist);
        rotor_index++;
    }
    if (diagnostics_active_) {
        diagnostics_.weighted_setup_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - setup_start).count();
    }

    return dist_vector;
}


void ConformationSearch::SystematicSearch() {
    // Systematic search: Rotate each one of the dihedral angles at a given step size

    // Setup chain
    Chain chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type, backbone_range_,
                runtime_params_.is_hexad, runtime_params_.build_strand, runtime_params_.strand_orientation,
                runtime_params_.glycosidic_bond_distance);

    // Determine the step size and the number of steps
    // The number of steps is (360/dihedral_step)^(number of rotors)
    double dihedral_step = runtime_params_.dihedral_step*M_PI/180.0;
    size_t steps_per_bond = (size_t) round(2*M_PI/dihedral_step);
    size_t search_size = (size_t) pow(steps_per_bond, rotor_vector.size());
    if (diagnostics_active_) {
        diagnostics_.systematic_angular_increment = dihedral_step;
        diagnostics_.systematic_per_rotor_grid_count.assign(rotor_vector.size(), steps_per_bond);
    }

    // Set all rotors to zero to start
    for (auto r: rotor_vector)
        setRotorAngle(r, 0.0);

    // Loop over the number of iterations
    for (size_t search_index = 0; search_index < search_size; ++search_index) {

        if (PyErr_CheckSignals() != 0) {
            py::error_already_set();
            return;
        }

        // print progress roughly every 10%
        if (fmod(search_index, search_size/10) == 0 && verbose_) {
            printProgress(search_index, search_size);
        }

        // Choose rotor to change
        auto proposal_start = chrono::steady_clock::now();
        int rotor_index = 0;
        for (int i = 1; i < rotor_vector.size(); i++){
            size_t d = pow(steps_per_bond, i);
            int accept = search_index%d;
            if (accept==0) {
                rotor_index = i;
            }
        }
        if (diagnostics_active_)
            diagnostics_.proposal_generation_seconds +=
                chrono::duration<double>(chrono::steady_clock::now() - proposal_start).count();
        vector<int> changed_rotors;

        // Set lower rotors to zero and start rotating
        for (int i=0; i < rotor_index; i++) {
            auto r = rotor_vector[i];
            setRotorAngle(r, 0.0);
            changed_rotors.push_back(i);
        }

        // Set dihedral angle
        auto r = rotor_vector[rotor_index];
        proposal_start = chrono::steady_clock::now();
        double angle = r->CalcTorsion(coords) + dihedral_step;
        if (diagnostics_active_)
            diagnostics_.proposal_generation_seconds +=
                chrono::duration<double>(chrono::steady_clock::now() - proposal_start).count();
        setRotorAngle(r, angle);
        changed_rotors.push_back(rotor_index);
        if (diagnostics_active_) {
            diagnostics_.systematic_grid_points_visited++;
        }
        vector<double> proposed_torsions =
            runtime_params_.diagnostics_trace ? currentTorsions() : vector<double>();
        ProposalTrace *trace = beginProposal(proposed_torsions, changed_rotors, "systematic_grid");

        // measure distance
        double cur_dist = timedMeasureDistance();
        finishTrace(trace, cur_dist);

        // if accept, add to vector of coord_vec_
        if (cur_dist < runtime_params_.max_distance) {
            if (diagnostics_active_)
                diagnostics_.distance_gate_passed++;
            // Generate chain and compute energies; check whether energies are less than thresholds
            auto data = chain.generateConformerData(coords, helical_params_, runtime_params_.energy_filter,
                                                    diagnosticsData());
            finishTrace(trace, cur_dist, &data);

            if (data.accepted) {
                // Save the candidate
                data.monomer_coord = new double[monomer_num_coords_];
                data.index = search_index;
                data.distance = cur_dist;
                memcpy(data.monomer_coord, coords, sizeof(double) * monomer_num_coords_);
                timeAcceptedOutput(data);
                delete[] data.monomer_coord;
                if (number_of_candidates == runtime_params_.num_candidates)
                    return;
            }
        } else if (trace) {
            trace->rejection_stage = RejectionStage::distance;
        }
    }

    return;
}

void ConformationSearch::writeDiagnostics() {
    ofstream stream(runtime_params_.diagnostics_file);
    if (!stream) {
        cerr << "Unable to write search diagnostics to " << runtime_params_.diagnostics_file << endl;
        return;
    }

    const char *commit_value = getenv("PNAB_COMMIT");
    const char *cpu_value = getenv("PNAB_CPU_COUNT");
    string commit = commit_value ? commit_value : "unknown";
    long cpu_count = 1;
    if (cpu_value) {
        char *end = nullptr;
        long parsed = strtol(cpu_value, &end, 10);
        if (end != cpu_value && parsed > 0)
            cpu_count = parsed;
    }
    double distance_mean = diagnostics_.closure_distance_evaluations
        ? diagnostics_.closure_distance_sum / diagnostics_.closure_distance_evaluations
        : numeric_limits<double>::quiet_NaN();

    stream << "{";
    stream << "\"schema_version\":1";
    stream << ",\"commit\":\"" << jsonEscape(commit) << "\"";
    stream << ",\"algorithm\":\"" << jsonEscape(runtime_params_.search_algorithm) << "\"";
    stream << ",\"seed\":" << runtime_params_.seed;
    stream << ",\"cpu_count\":" << cpu_count;
    stream << ",\"start_timestamp\":\"" << diagnostics_start_timestamp_ << "\"";
    stream << ",\"finish_timestamp\":\"" << diagnostics_finish_timestamp_ << "\"";
    stream << ",\"wall_seconds\":"; jsonNumber(stream, diagnostics_.wall_seconds);

    stream << ",\"input_configuration\":{";
    stream << "\"prefix\":\"" << jsonEscape(prefix_) << "\"";
    stream << ",\"backbone\":{\"file_path\":\"" << jsonEscape(backbone_.file_path) << "\"";
    stream << ",\"interconnects\":[" << backbone_.interconnects[0] << "," << backbone_.interconnects[1] << "]";
    stream << ",\"linker\":[" << backbone_.linker[0] << "," << backbone_.linker[1] << "]";
    stream << ",\"fixed_bonds\":[";
    for (size_t i = 0; i < backbone_.fixed_bonds.size(); ++i) {
        if (i) stream << ",";
        jsonArray(stream, backbone_.fixed_bonds[i]);
    }
    stream << "]}";
    stream << ",\"bases\":[";
    const vector<Base> &defined_bases = bases_.getDefinedBases();
    for (size_t i = 0; i < defined_bases.size(); ++i) {
        if (i) stream << ",";
        const Base &base = defined_bases[i];
        stream << "{\"name\":\"" << jsonEscape(base.name) << "\",\"code\":\""
               << jsonEscape(base.code) << "\",\"pair_name\":\"" << jsonEscape(base.pair_name)
               << "\",\"file_path\":\"" << jsonEscape(base.file_path) << "\",\"linker\":["
               << base.linker[0] << "," << base.linker[1] << "]}";
    }
    stream << "]";
    stream << ",\"strand\":[";
    for (size_t i = 0; i < runtime_params_.strand.size(); ++i) {
        if (i) stream << ",";
        stream << "\"" << jsonEscape(runtime_params_.strand[i]) << "\"";
    }
    stream << "],\"build_strand\":"; jsonArray(stream, runtime_params_.build_strand);
    stream << ",\"strand_orientation\":"; jsonArray(stream, runtime_params_.strand_orientation);
    stream << ",\"is_hexad\":" << (runtime_params_.is_hexad ? "true" : "false");
    stream << ",\"force_field\":\"" << jsonEscape(runtime_params_.ff_type) << "\"";
    stream << ",\"helical_parameters\":{";
    stream << "\"is_helical\":" << (helical_params_.is_helical ? "true" : "false");
    stream << ",\"h_rise\":"; jsonNumber(stream, helical_params_.h_rise);
    stream << ",\"h_twist\":"; jsonNumber(stream, helical_params_.h_twist);
    stream << ",\"inclination\":"; jsonNumber(stream, helical_params_.inclination);
    stream << ",\"tip\":"; jsonNumber(stream, helical_params_.tip);
    stream << ",\"x_displacement\":"; jsonNumber(stream, helical_params_.x_displacement);
    stream << ",\"y_displacement\":"; jsonNumber(stream, helical_params_.y_displacement);
    stream << "}}";

    stream << ",\"rotors\":{";
    stream << "\"count\":" << rotor_vector.size() << ",\"order\":[";
    for (size_t i = 0; i < rotor_vector.size(); ++i) {
        if (i) stream << ",";
        vector<int> atoms = rotor_vector[i]->GetDihedralAtoms();
        jsonArray(stream, atoms);
    }
    stream << "]}";

    stream << ",\"parameters\":{";
    stream << "\"num_steps\":" << runtime_params_.num_steps;
    stream << ",\"num_candidates\":" << runtime_params_.num_candidates;
    stream << ",\"dihedral_step\":"; jsonNumber(stream, runtime_params_.dihedral_step);
    stream << ",\"weighting_temperature\":"; jsonNumber(stream, runtime_params_.weighting_temperature);
    stream << ",\"monte_carlo_temperature\":"; jsonNumber(stream, runtime_params_.monte_carlo_temperature);
    stream << ",\"population_size\":" << runtime_params_.population_size;
    stream << ",\"mutation_rate\":"; jsonNumber(stream, runtime_params_.mutation_rate);
    stream << ",\"crossover_rate\":"; jsonNumber(stream, runtime_params_.crossover_rate);
    stream << "}";

    stream << ",\"thresholds\":{";
    stream << "\"maximum_distance\":"; jsonNumber(stream, runtime_params_.max_distance);
    stream << ",\"energy_filter\":"; jsonArray(stream, runtime_params_.energy_filter);
    stream << "}";

#define PNAB_JSON_COUNTER(name) stream << ",\"" #name "\":" << diagnostics_.name
    stream << ",\"counters\":{\"proposals\":" << diagnostics_.proposals;
    PNAB_JSON_COUNTER(coordinate_update_failures);
    PNAB_JSON_COUNTER(distance_transition_accepted);
    PNAB_JSON_COUNTER(distance_transition_rejected);
    PNAB_JSON_COUNTER(distance_gate_passed);
    PNAB_JSON_COUNTER(bond_rejected);
    PNAB_JSON_COUNTER(angle_rejected);
    PNAB_JSON_COUNTER(torsion_rejected);
    PNAB_JSON_COUNTER(vdw_rejected);
    PNAB_JSON_COUNTER(vdw_nan);
    PNAB_JSON_COUNTER(total_rejected);
    PNAB_JSON_COUNTER(total_nan);
    PNAB_JSON_COUNTER(duplicate_skipped);
    PNAB_JSON_COUNTER(accepted);
    PNAB_JSON_COUNTER(torsion_vectors_proposed);
    PNAB_JSON_COUNTER(closure_distance_evaluations);
    PNAB_JSON_COUNTER(full_chain_constructions);
    PNAB_JSON_COUNTER(bond_evaluations);
    PNAB_JSON_COUNTER(angle_evaluations);
    PNAB_JSON_COUNTER(torsion_evaluations);
    PNAB_JSON_COUNTER(vdw_evaluations);
    PNAB_JSON_COUNTER(total_energy_evaluations);
    stream << "}";
#undef PNAB_JSON_COUNTER

#define PNAB_JSON_TIMING(name) stream << ",\"" #name "\":"; jsonNumber(stream, diagnostics_.name)
    stream << ",\"timings_seconds\":{\"proposal_generation_seconds\":";
    jsonNumber(stream, diagnostics_.proposal_generation_seconds);
    PNAB_JSON_TIMING(rotor_coordinate_update_seconds);
    PNAB_JSON_TIMING(closure_distance_seconds);
    PNAB_JSON_TIMING(full_chain_construction_seconds);
    PNAB_JSON_TIMING(bond_energy_seconds);
    PNAB_JSON_TIMING(angle_energy_seconds);
    PNAB_JSON_TIMING(torsion_energy_seconds);
    PNAB_JSON_TIMING(vdw_energy_seconds);
    PNAB_JSON_TIMING(total_energy_seconds);
    PNAB_JSON_TIMING(duplicate_checking_seconds);
    PNAB_JSON_TIMING(accepted_output_seconds);
    stream << "}";
#undef PNAB_JSON_TIMING

    stream << ",\"closure_distance_distribution\":{";
    stream << "\"minimum\":"; jsonNumber(stream, diagnostics_.closure_distance_minimum);
    stream << ",\"mean\":"; jsonNumber(stream, distance_mean);
    stream << ",\"histogram_bin_width\":0.1,\"histogram_upper_bound\":10.0";
    stream << ",\"histogram_last_bin_includes_overflow\":true,\"histogram\":";
    jsonArray(stream, diagnostics_.closure_distance_histogram);
    stream << "}";

    stream << ",\"stage_funnel\":{";
    stream << "\"torsion_vectors_proposed\":" << diagnostics_.torsion_vectors_proposed;
    stream << ",\"closure_distance_evaluations\":" << diagnostics_.closure_distance_evaluations;
    stream << ",\"distance_gate_passed\":" << diagnostics_.distance_gate_passed;
    stream << ",\"full_chain_constructions\":" << diagnostics_.full_chain_constructions;
    stream << ",\"bond_evaluations\":" << diagnostics_.bond_evaluations;
    stream << ",\"angle_evaluations\":" << diagnostics_.angle_evaluations;
    stream << ",\"torsion_evaluations\":" << diagnostics_.torsion_evaluations;
    stream << ",\"vdw_evaluations\":" << diagnostics_.vdw_evaluations;
    stream << ",\"total_energy_evaluations\":" << diagnostics_.total_energy_evaluations;
    stream << ",\"accepted\":" << diagnostics_.accepted << "}";

    stream << ",\"minimum_observed_energies\":{";
    stream << "\"bond\":"; jsonNumber(stream, diagnostics_.minimum_bond_energy);
    stream << ",\"angle\":"; jsonNumber(stream, diagnostics_.minimum_angle_energy);
    stream << ",\"torsion\":"; jsonNumber(stream, diagnostics_.minimum_torsion_energy);
    stream << ",\"vdw\":"; jsonNumber(stream, diagnostics_.minimum_vdw_energy);
    stream << ",\"total\":"; jsonNumber(stream, diagnostics_.minimum_total_energy);
    stream << "}";

    stream << ",\"angle_energy_terms\":{";
    stream << "\"capture_policy\":\"minimum_angle_energy_evaluated_structure\"";
    stream << ",\"energy_unit\":\"kcal/mol\",\"angle_unit\":\"degree\"";
    stream << ",\"force_constant_unit\":\"mdyne angstrom/radian^2\"";
    stream << ",\"aggregate_angle_energy\":"; jsonNumber(stream, diagnostics_.angle_terms_aggregate_energy);
    stream << ",\"summed_term_energy\":"; jsonNumber(stream, diagnostics_.angle_terms_sum);
    stream << ",\"aggregate_threshold\":"; jsonNumber(stream, diagnostics_.angle_terms_aggregate_threshold);
    stream << ",\"per_term_condition_exists\":false,\"terms\":[";
    for (size_t i = 0; i < diagnostics_.angle_energy_terms.size(); ++i) {
        if (i) stream << ",";
        const auto &term = diagnostics_.angle_energy_terms[i];
        stream << "{\"term_index\":" << term.term_index;
        stream << ",\"stable_identifier\":\"" << jsonEscape(term.stable_identifier) << "\"";
        stream << ",\"atom_indices\":[" << term.atoms[0].atom_index << "," << term.atoms[1].atom_index
               << "," << term.atoms[2].atom_index << "]";
        stream << ",\"atoms\":[";
        for (size_t j = 0; j < term.atoms.size(); ++j) {
            if (j) stream << ",";
            const auto &atom = term.atoms[j];
            stream << "{\"atom_index\":" << atom.atom_index;
            stream << ",\"atom_name\":\"" << jsonEscape(atom.atom_name) << "\"";
            stream << ",\"residue_name\":\"" << jsonEscape(atom.residue_name) << "\"";
            stream << ",\"residue_number\":" << atom.residue_number;
            stream << ",\"chain_identifier\":\"" << jsonEscape(atom.chain_identifier) << "\"";
            stream << ",\"source_molecule\":\"" << jsonEscape(atom.source_molecule) << "\"";
            stream << ",\"source_atom_index\":" << atom.source_atom_index;
            stream << ",\"source_atom_name\":\"" << jsonEscape(atom.source_atom_name) << "\"";
            stream << ",\"source_unit\":\"" << jsonEscape(atom.source_unit) << "\"}";
        }
        stream << "]";
        stream << ",\"mmff94_atom_types\":[" << term.mmff94_atom_types[0] << ","
               << term.mmff94_atom_types[1] << "," << term.mmff94_atom_types[2] << "]";
        stream << ",\"mmff94_angle_class\":" << term.mmff94_angle_class;
        stream << ",\"measured_angle_degrees\":"; jsonNumber(stream, term.measured_angle_degrees);
        stream << ",\"reference_angle_degrees\":"; jsonNumber(stream, term.reference_angle_degrees);
        stream << ",\"force_constant\":"; jsonNumber(stream, term.force_constant);
        stream << ",\"energy_contribution\":"; jsonNumber(stream, term.energy_contribution);
        stream << ",\"per_term_condition_exists\":" << (term.per_term_condition_exists ? "true" : "false");
        stream << ",\"crosses_per_term_condition\":null";
        stream << ",\"involves_recognition_unit\":" << (term.involves_recognition_unit ? "true" : "false");
        stream << ",\"structural_location\":\"" << jsonEscape(term.structural_location) << "\"}";
    }
    stream << "]}";

    const auto &seam = diagnostics_.seam_orientation;
    stream << ",\"periodic_seam_orientation\":{";
    stream << "\"capture_policy\":\"minimum_angle_energy_evaluated_structure\"";
    stream << ",\"observational_only\":true";
    stream << ",\"available\":" << (seam.available ? "true" : "false");
    stream << ",\"reason\":\"" << jsonEscape(seam.reason) << "\"";
    stream << ",\"seam_atom_indices\":[" << seam.seam_atom_indices[0] << ","
           << seam.seam_atom_indices[1] << "]";
    stream << ",\"seam_bond_length_angstrom\":"; jsonNumber(stream, seam.seam_bond_length);
    stream << ",\"endpoint_bond_vector_mismatch_degrees\":";
    jsonNumber(stream, seam.endpoint_bond_vector_mismatch_degrees);
    stream << ",\"endpoint_vectors_available\":"
           << (seam.endpoint_vectors_available ? "true" : "false");
    stream << ",\"linker_frame_rotation_mismatch_degrees\":";
    jsonNumber(stream, seam.linker_frame_rotation_mismatch_degrees);
    stream << ",\"linker_frames_available\":"
           << (seam.linker_frames_available ? "true" : "false");
    stream << ",\"relative_frame_determinant\":";
    jsonNumber(stream, seam.relative_frame_determinant);
    stream << ",\"plane_normal_mismatch_degrees\":";
    jsonNumber(stream, seam.plane_normal_mismatch_degrees);
    stream << ",\"plane_normals_available\":"
           << (seam.plane_normals_available ? "true" : "false");
    stream << ",\"adjacent_angles\":[";
    for (size_t index = 0; index < seam.adjacent_angles_degrees.size(); ++index) {
        if (index) stream << ",";
        const auto &atoms = seam.adjacent_angle_atom_indices[index];
        stream << "{\"atom_indices\":[" << atoms[0] << "," << atoms[1] << "," << atoms[2]
               << "],\"degrees\":";
        jsonNumber(stream, seam.adjacent_angles_degrees[index]);
        stream << ",\"outer_bond_length_angstrom\":";
        jsonNumber(stream, seam.adjacent_outer_bond_lengths[index]);
        stream << "}";
    }
    stream << "]}";

    stream << ",\"monte_carlo\":{";
    stream << "\"attempted_transitions\":" << diagnostics_.mc_attempted_transitions;
    stream << ",\"transitions_accepted_by_distance_rule\":" << diagnostics_.distance_transition_accepted;
    stream << ",\"transitions_rejected_by_distance_rule\":" << diagnostics_.distance_transition_rejected;
    stream << ",\"final_distance_gate_passed\":" << diagnostics_.mc_final_distance_gate_passed;
    stream << ",\"rotor_change_counts\":"; jsonArray(stream, diagnostics_.mc_rotor_change_counts);
    stream << "}";

    stream << ",\"genetic_algorithm\":{";
    stream << "\"initial_population_evaluations\":" << diagnostics_.ga_initial_population_evaluations;
    stream << ",\"offspring_evaluations\":" << diagnostics_.ga_offspring_evaluations;
    stream << ",\"generations_completed\":" << diagnostics_.ga_generations_completed;
    stream << ",\"crossover_events\":" << diagnostics_.ga_crossover_events;
    stream << ",\"mutation_events\":" << diagnostics_.ga_mutation_events;
    stream << ",\"self_mating_events\":" << diagnostics_.ga_self_mating_events;
    stream << ",\"duplicate_suppressions\":" << diagnostics_.ga_duplicate_suppressions;
    stream << ",\"generation_summaries\":[";
    for (size_t i = 0; i < diagnostics_.ga_generations.size(); ++i) {
        if (i) stream << ",";
        const auto &summary = diagnostics_.ga_generations[i];
        stream << "{\"generation\":" << summary.generation << ",\"best_distance\":";
        jsonNumber(stream, summary.best_distance);
        stream << ",\"mean_distance\":"; jsonNumber(stream, summary.mean_distance);
        stream << ",\"distance_variance\":"; jsonNumber(stream, summary.distance_variance);
        stream << "}";
    }
    stream << "]}";

    stream << ",\"weighted\":{";
    stream << "\"temperature\":"; jsonNumber(stream, diagnostics_.weighting_temperature);
    stream << ",\"setup_seconds\":"; jsonNumber(stream, diagnostics_.weighted_setup_seconds);
    stream << ",\"distributions\":[";
    for (size_t i = 0; i < diagnostics_.weighted_distributions.size(); ++i) {
        if (i) stream << ",";
        const auto &summary = diagnostics_.weighted_distributions[i];
        stream << "{\"rotor_index\":" << summary.rotor_index;
        stream << ",\"checksum\":\"" << summary.checksum << "\",\"minimum_weight\":";
        jsonNumber(stream, summary.minimum_weight);
        stream << ",\"maximum_weight\":"; jsonNumber(stream, summary.maximum_weight);
        stream << "}";
    }
    stream << "]}";

    stream << ",\"systematic\":{";
    stream << "\"grid_points_visited\":" << diagnostics_.systematic_grid_points_visited;
    stream << ",\"angular_increment_radians\":";
    jsonNumber(stream, diagnostics_.systematic_angular_increment);
    stream << ",\"per_rotor_grid_count\":";
    jsonArray(stream, diagnostics_.systematic_per_rotor_grid_count);
    stream << "}";

    stream << ",\"proposal_trace\":[";
    for (size_t i = 0; i < diagnostics_.trace.size(); ++i) {
        if (i) stream << ",";
        const ProposalTrace &trace = diagnostics_.trace[i];
        stream << "{\"proposal_index\":" << trace.proposal_index << ",\"torsions_radians\":";
        jsonArray(stream, trace.torsions);
        stream << ",\"changed_rotors\":"; jsonArray(stream, trace.changed_rotors);
        stream << ",\"operation\":\"" << jsonEscape(trace.operation) << "\"";
        stream << ",\"closure_distance\":"; jsonNumber(stream, trace.closure_distance);
        stream << ",\"first_rejection_stage\":\"" << rejectionStageName(trace.rejection_stage) << "\"";
        stream << ",\"energies\":{\"bond\":"; jsonNumber(stream, trace.bond_energy);
        stream << ",\"angle\":"; jsonNumber(stream, trace.angle_energy);
        stream << ",\"torsion\":"; jsonNumber(stream, trace.torsion_energy);
        stream << ",\"vdw\":"; jsonNumber(stream, trace.vdw_energy);
        stream << ",\"total\":"; jsonNumber(stream, trace.total_energy);
        stream << "},\"accepted\":" << (trace.accepted ? "true" : "false");
        stream << ",\"monte_carlo\":{\"previous_distance\":";
        jsonNumber(stream, trace.previous_distance);
        stream << ",\"proposed_distance\":"; jsonNumber(stream, trace.closure_distance);
        stream << ",\"transition_probability\":"; jsonNumber(stream, trace.transition_probability);
        stream << ",\"sampled_random\":"; jsonNumber(stream, trace.sampled_random);
        stream << ",\"rollback\":" << (trace.rollback ? "true" : "false");
        stream << ",\"retained_state\":" << (trace.retained_state ? "true" : "false") << "}";
        stream << ",\"genetic_algorithm\":{\"generation\":" << trace.generation;
        stream << ",\"child_index\":" << trace.child_index;
        stream << ",\"parent_ranks\":[" << trace.parent_rank_1 << "," << trace.parent_rank_2 << "]";
        stream << ",\"crossover_locus\":" << trace.crossover_locus;
        stream << ",\"mutation_locus\":" << trace.mutation_locus << "}}";
    }
    stream << "]}";
    stream << "\n";
}

void ConformationSearch::printProgress(std::size_t search_index, std::size_t search_size) {
    // Print progress
    cout << prefix_ << ": ";
    cout << 100 * static_cast<double>(search_index) / search_size;
    cout << "%\tAccepted: " << number_of_candidates << endl;
}

double ConformationSearch::measureDistance(double *coords, unsigned head, unsigned tail) {
    // Measure distance between atom linkers in two consecutive backbones
    auto hi = 3 * (head - 1), ti = 3 * (tail - 1);
    vector3 head_coord(coords[hi], coords[hi + 1], coords[hi + 2]);
    vector3 tail_coord(coords[ti], coords[ti + 1], coords[ti + 2]);

    // Perform the global rotation and translation for both the head and the tail
    tail_coord *= glbl_rot_;
    tail_coord += glbl_translate_;
    head_coord *= glbl_rot_;
    head_coord += glbl_translate_;
    // Perform the step translation and rotation to get the coordinate for the tail
    // atom in the next nucleotide
    tail_coord *= step_rot_;
    tail_coord += step_translate_;

    // Return the distance
    return sqrt(head_coord.distSq(tail_coord));
}

void ConformationSearch::reportData(PNAB::ConformerData &conf_data) {
    
    // Increase number of accepted candidates
    number_of_candidates += 1;

    // Setup variables for saving the structure of the accepted candidate
    ostringstream strs;
    filebuf fb;
    stringstream output_stringstream;

    // Set output format
    conv_.SetOutFormat("PDB");

    // Clear string stream
    strs.str(std::string());

    // All conformers are named prefix_ + "_" + index
    strs << prefix_ << "_" << conf_data.index << ".pdb";

    // Open file for writing...
    fb.open(strs.str().c_str(), std::ios::out);
    ostream fileStream(&fb);

    // Set conformer data and save to file
    conf_data.molecule.SetTitle(strs.str().c_str());

    OBPairData *pairdata = new OBPairData;
    pairdata->SetAttribute("AUTHOR");
    pairdata->SetValue("    The proto-Nucleic Acid Builder");
    conf_data.molecule.CloneData(pairdata);
    delete pairdata;

    vector<string> labels;   
    vector<double> data;
    if (helical_params_.is_helical) {
        labels = {"Helical Rise (Angstroms)", "X-Displacement (Angstroms)", "Y-Displacement (Angstrom)",
                  "Helical Twist (degrees)", "Inclination (degrees)", "Tip (degrees)",
                  };
        data = {helical_params_.h_rise, helical_params_.x_displacement, helical_params_.y_displacement,
                helical_params_.h_twist, helical_params_.inclination, helical_params_.tip};
    }

    else {
        labels = {"Rise (Angstroms)", "Shift (Angstroms)", "Slide (Angstrom)",
                  "Twist (degrees)", "Roll (degrees)", "Tilt (degrees)",
                  };
        data = {helical_params_.rise, helical_params_.shift, helical_params_.slide,
                helical_params_.twist, helical_params_.roll, helical_params_.tilt};
    }

    vector<string> labels2 = {"Shear (Angstroms)", "Stretch (Angstroms)", "Stagger (Angstroms)", 
                              "Buckle (degrees)", "Propeller (degrees)", "Opening (degrees)",
                              "Distance (Angstroms)", "Bond Energy (kcal/mol)", "Angle Energy (kcal/mol)", "Torsion Energy (kcal/mol/nucleotide)",
                              "Van der Waals Energy (kcal/mol/nucleotide)", "Total Energy (kcal/mol/nucleotide)"};
    vector<double> data2 = {helical_params_.shear, helical_params_.stretch, helical_params_.stagger,
                            helical_params_.buckle, helical_params_.propeller, helical_params_.opening,
                            conf_data.distance, conf_data.bondE, conf_data.angleE, conf_data.torsionE, conf_data.VDWE, conf_data.total_energy};

    labels.insert(labels.end(), labels2.begin(), labels2.end());
    data.insert(data.end(), data2.begin(), data2.end());

    for (int i=0; i < rotor_vector.size(); i++) {
        labels.push_back("Dihedral " + to_string(i+1) + " (degrees)");
        double angle = rotor_vector[i]->CalcTorsion(conf_data.monomer_coord) * 180.0/M_PI;
        conf_data.dihedral_angles.push_back(angle);
        data.push_back(angle);
    }

    for (int i=0; i < 18 + rotor_vector.size(); i++) {
        OBPairData *pairdata = new OBPairData;
        pairdata->SetAttribute("TITLE");
        pairdata->SetValue("    " + labels[i] + ": " + to_string(data[i]));
        conf_data.molecule.CloneData(pairdata);
        delete pairdata;
    }

    conv_.SetOutStream(&fileStream);
    conv_.Write(&conf_data.molecule);
    fb.close();

    // Now we store the properties of the accepted candidates
    auto v = conf_data;
    output_stringstream << prefix_ << ", " << v.index  << ", " << v.distance << ", " << v.bondE << ", " << v.angleE << ", "
        << v.torsionE << ", " << v.VDWE << ", " << v.total_energy;
    for (auto angle: v.dihedral_angles)
        output_stringstream << ", " << angle;
    output_stringstream << endl;

    // Update the output string
    output_string += output_stringstream.str();

    return;
}
