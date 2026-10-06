#include <algorithm>
#include <numeric>
#include <string>
#include "state.hpp"
#include <limits>
/**
 * @brief A struct to store the state of the model
 * S_H, E_H, IS_H, I1_H, I2_H and R_H are \ref num_pop_classes element std::arrays of integers
 * corresponding to the population in each population class
 * S_A, E_A, I_A, P_V, S_V, G_V, E1_V, E2_V, E3_V, I_V are all individual integers
 */

State::State(
    std::array<int,num_pop_classes> const& S_H,
    std::array<int,num_pop_classes> const& E_H,
    std::array<int,num_pop_classes> const& IS_H,
    std::array<int,num_pop_classes> const& I1_H,
    std::array<int,num_pop_classes> const& I2_H,
    std::array<int,num_pop_classes> const& R_H,
    std::array<double,num_vector_classes> P_V,
    std::array<double,num_vector_classes> S_V,
    std::array<double,num_vector_classes> G_V,
    std::array<double,num_vector_classes> E1_V,
    std::array<double,num_vector_classes> E2_V,
    std::array<double,num_vector_classes> E3_V,
    std::array<double,num_vector_classes> I_V,
    std::array<double,num_vector_classes> vector_control_area_weight
) :
    S_H(S_H),
    E_H(E_H),
    IS_H(IS_H),
    I1_H(I1_H),
    I2_H(I2_H),
    R_H(R_H),
    P_V(P_V),
    S_V(S_V),
    G_V(G_V),
    E1_V(E1_V),
    E2_V(E2_V),
    E3_V(E3_V),
    I_V(I_V),
    vector_control_area_weight(vector_control_area_weight)
{}

State::State(
    std::array<int,num_pop_classes> const& S_H,
    std::array<int,num_pop_classes> const& E_H,
    std::array<int,num_pop_classes> const& IS_H,
    std::array<int,num_pop_classes> const& I1_H,
    std::array<int,num_pop_classes> const& I2_H,
    std::array<int,num_pop_classes> const& R_H,
    int S_A,
    int E_A,
    int I_A,
    std::array<double,num_vector_classes> P_V,
    std::array<double,num_vector_classes> S_V,
    std::array<double,num_vector_classes> G_V,
    std::array<double,num_vector_classes> E1_V,
    std::array<double,num_vector_classes> E2_V,
    std::array<double,num_vector_classes> E3_V,
    std::array<double,num_vector_classes> I_V,
    std::array<double,num_vector_classes> vector_control_area_weight
) : State(S_H,E_H,IS_H,I1_H,I2_H,R_H,P_V,S_V,G_V,E1_V,E2_V,E3_V,I_V,vector_control_area_weight) {
    if (S_H[num_pop_classes_screened] != S_A && S_H[num_pop_classes_screened] > 0 && S_A > 0) {
        throw std::string("Conflicting values of S_A: ") + std::to_string(S_H[num_pop_classes_screened]) + ", " + std::to_string(S_A);
    }
    if (E_H[num_pop_classes_screened] != E_A && E_H[num_pop_classes_screened] > 0 && E_A > 0) {
        throw std::string("Conflicting values of E_A: ") + std::to_string(E_H[num_pop_classes_screened]) + ", " + std::to_string(E_A);
    }
    if (I1_H[num_pop_classes_screened] != I_A && I1_H[num_pop_classes_screened] > 0 && I_A > 0) {
        throw std::string("Conflicting values of I_A: ") + std::to_string(I1_H[num_pop_classes_screened]) + ", " + std::to_string(I_A);
    }
    this->S_H[num_pop_classes_screened] += S_A;
    this->E_H[num_pop_classes_screened] += E_A;
    this->I1_H[num_pop_classes_screened] += I_A;
}

double State::I_V_weighted(double vector_population_weight) {
    return I_V[0] * vector_population_weight + I_V[1] * (1 - vector_population_weight);
}

void State::modifyVectorCoverage(double new_coverage){
    const std::array<double,num_vector_classes> old_coverage = vector_control_area_weight;

    if (new_coverage > old_coverage[0]) {
        P_V[0]  = (old_coverage[0] * P_V[0]  + (new_coverage - old_coverage[0]) * P_V[1])  / new_coverage;
        S_V[0]  = (old_coverage[0] * S_V[0]  + (new_coverage - old_coverage[0]) * S_V[1])  / new_coverage;
        G_V[0]  = (old_coverage[0] * G_V[0]  + (new_coverage - old_coverage[0]) * G_V[1])  / new_coverage;
        E1_V[0] = (old_coverage[0] * E1_V[0] + (new_coverage - old_coverage[0]) * E1_V[1]) / new_coverage;
        E2_V[0] = (old_coverage[0] * E2_V[0] + (new_coverage - old_coverage[0]) * E2_V[1]) / new_coverage;
        E3_V[0] = (old_coverage[0] * E3_V[0] + (new_coverage - old_coverage[0]) * E3_V[1]) / new_coverage;
        I_V[0]  = (old_coverage[0] * I_V[0]  + (new_coverage - old_coverage[0]) * I_V[1])  / new_coverage;
        vector_control_area_weight = {new_coverage,1-new_coverage};
    } else if (new_coverage < old_coverage[0]) {
        P_V[1]  = (old_coverage[1] * P_V[1]  + (old_coverage[0] - new_coverage) * P_V[0])  / (1 - new_coverage);
        S_V[1]  = (old_coverage[1] * S_V[1]  + (old_coverage[0] - new_coverage) * S_V[0])  / (1 - new_coverage);
        G_V[1]  = (old_coverage[1] * G_V[1]  + (old_coverage[0] - new_coverage) * G_V[0])  / (1 - new_coverage);
        E1_V[1] = (old_coverage[1] * E1_V[1] + (old_coverage[0] - new_coverage) * E1_V[0]) / (1 - new_coverage);
        E2_V[1] = (old_coverage[1] * E2_V[1] + (old_coverage[0] - new_coverage) * E2_V[0]) / (1 - new_coverage);
        E3_V[1] = (old_coverage[1] * E3_V[1] + (old_coverage[0] - new_coverage) * E3_V[0]) / (1 - new_coverage);
        I_V[1]  = (old_coverage[1] * I_V[1]  + (old_coverage[0] - new_coverage) * I_V[0])  / (1 - new_coverage);
        vector_control_area_weight = {new_coverage,1-new_coverage};
    }
}

bool State::isEliminated(bool humans, bool animals) const {
    ptrdiff_t not_humans_offset = humans ? 0 : 4;
    ptrdiff_t not_animals_offset = animals ? 0 : -2;
    return (
        std::all_of(E_H.begin() + not_humans_offset,E_H.end() + not_animals_offset,[](int x){return x==0;}) &&
        std::all_of(IS_H.begin() + not_humans_offset,IS_H.end() + not_animals_offset,[](int x){return x==0;}) &&
        std::all_of(I1_H.begin() + not_humans_offset,I1_H.end() + not_animals_offset,[](int x){return x==0;}) &&
        std::all_of(I2_H.begin() + not_humans_offset,I2_H.end() + not_animals_offset,[](int x){return x==0;})
    );
}

int State::numInfected(bool count_humans, bool count_asymptomatics, bool count_animals) const {
    int total_E_H  = std::accumulate(E_H.begin(), E_H.begin()  + num_pop_classes_screened,0);
    int total_IS_H = std::accumulate(IS_H.begin(),IS_H.begin() + num_pop_classes_screened,0);
    int total_I1_H = std::accumulate(I1_H.begin(),I1_H.begin() + num_pop_classes_screened,0);
    int total_I2_H = std::accumulate(I2_H.begin(),I2_H.begin() + num_pop_classes_screened,0);
    int total_animals = E_H[num_pop_classes_screened]+I1_H[num_pop_classes_screened];
    int total_humans = total_E_H + total_I1_H + total_I2_H + (count_asymptomatics * total_IS_H);

    return (count_humans*total_humans + count_animals*total_animals);
}

std::array<int,num_pop_classes> State::N_H() const {
    std::array<int,num_pop_classes> out {0};
    for (size_t i = 0; i < num_pop_classes; ++i) {
        out[i] = S_H[i]+E_H[i]+IS_H[i]+I1_H[i]+I2_H[i]+R_H[i];
    }
    return out;
}

void State::blankVectors() {
    for (size_t i = 0; i < num_vector_classes; ++i) {
        P_V[i] = S_V[i] = G_V[i] = E1_V[i] = E2_V[i] = E3_V[i] = I_V[i] = std::numeric_limits<double>::quiet_NaN();
    }
}

std::string State::print() const {
    std::string out_string = "";
    for (size_t i = 0; i < num_pop_classes; ++i) {
        out_string += "Hosts[" + std::to_string(i) + "]:";
        out_string += "S:" + std::to_string(S_H[i]);
        out_string += "E:" + std::to_string(E_H[i]);
        out_string += "IS:" + std::to_string(IS_H[i]);
        out_string += "I1:" + std::to_string(I1_H[i]);
        out_string += "I2:" + std::to_string(I2_H[i]);
        out_string += "R:" + std::to_string(R_H[i]) + "|";
    }
    for (size_t i = 0; i < num_vector_classes; ++i) {
        out_string += "Vectors:";
        out_string += "P:" + std::to_string(P_V[i]);
        out_string += "S:" + std::to_string(S_V[i]);
        out_string += "G:" + std::to_string(G_V[i]);
        out_string += "E1:" + std::to_string(E1_V[i]);
        out_string += "E2:" + std::to_string(E2_V[i]);
        out_string += "E3:" + std::to_string(E3_V[i]);
        out_string += "I:" + std::to_string(I_V[i]) + "|";
    }
    
    return out_string;
}

State& State::operator+=(State const& state_diff) {
    for (size_t i = 0; i < num_pop_classes; ++i) {
        S_H[i] += state_diff.S_H[i];
        E_H[i] += state_diff.E_H[i];
        IS_H[i] += state_diff.IS_H[i];
        I1_H[i] += state_diff.I1_H[i];
        I2_H[i] += state_diff.I2_H[i];
        R_H[i] += state_diff.R_H[i];
    }
    for (size_t i = 0; i < num_vector_classes; ++i) {
        P_V[i] += state_diff.P_V[i];
        S_V[i] += state_diff.S_V[i];
        G_V[i] += state_diff.G_V[i];
        E1_V[i] += state_diff.E1_V[i];
        E2_V[i] += state_diff.E2_V[i];
        E3_V[i] += state_diff.E3_V[i];
        I_V[i] += state_diff.I_V[i];
    }
    return *this;
}
