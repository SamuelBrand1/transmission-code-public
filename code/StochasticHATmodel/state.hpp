#pragma once
// #ifndef STATE_IMPORTED_
// #define STATE_IMPORTED_
/**
 * @var num_pop_classes_screened
 * @brief Number of human population classes
 */
#define num_pop_classes_screened 4
/**
 * @var num_pop_classes
 * @brief Number of human+animal classes
 */
#define num_pop_classes 6
/**
 * @var num_pop_classes
 * @brief Number of vector classes for the metapopulation model
 */
#define num_vector_classes 2

#include <array>
#include <string>


struct State {

    State(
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
    );

    State(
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
    );

    std::array<int,num_pop_classes>
        S_H, E_H, IS_H,
        I1_H, I2_H, R_H;
    std::array<double,num_vector_classes>
        P_V, S_V, G_V, E1_V,
        E2_V, E3_V, I_V, vector_control_area_weight;
    
    double I_V_weighted(double vector_population_weight);
    void modifyVectorCoverage(double new_coverage);

    bool isEliminated(bool humans = true, bool animals = true) const;
    void blankVectors();

    std::string print() const;

    State& operator+=(State const& state_diff);

    int numInfected(bool count_humans = true, bool count_asymptomatics = true, bool count_animals = false) const;

    std::array<int,num_pop_classes> N_H() const;
};
//#endif
