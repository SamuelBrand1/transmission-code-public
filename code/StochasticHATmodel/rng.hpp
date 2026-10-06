#pragma once
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_pow_int.h>
#include <cmath>
#include <array>

struct RNG_Factory {
    gsl_rng* generator;

    RNG_Factory();

    void seed(unsigned long seed) const;

    int ran_poisson(double mu, unsigned long hash_val = 0);
    int ran_hypergeometric(int n1, int n2, int t, unsigned long hash_val = 0);
    int ran_binomial(double p, int n, unsigned long hash_val = 0);
    template <size_t N>
    std::array<int,N> ran_multinomial(std::array<double,N> p, int n, unsigned long hash_val = 0);
    int ran_beta_binomial_alpha_beta(double a, double b, int n, unsigned long hash_val = 0);
    double ran_beta(double a, double b, unsigned long hash_val = 0);
    int ran_beta_binomial_p_rho(double p, double rho, int n, unsigned long hash_val = 0);
    int ran_summed_bernoulli(double rate, int n, unsigned long hash_val = 0);
    int ran_summed_truncated_bernoulli(double rate, int n, unsigned long hash_val = 0);
    static unsigned long calculate_hash(int const &t, int const &Salt, int const &event_num);

};

template <size_t N>
std::array<int, N> RNG_Factory::ran_multinomial(std::array<double, N> p, int n, unsigned long hash_val) {
    std::array<unsigned int, N> outputs = {};
    gsl_ran_multinomial(generator, N, n, p.begin(), outputs.begin());
    std::array<int, N> outputs_signed = {};
    // Hopefully the compiler will optimise this copy away!
    std::copy(outputs.begin(),outputs.end(),outputs_signed.begin());
    return outputs_signed;
}

extern RNG_Factory rng;
