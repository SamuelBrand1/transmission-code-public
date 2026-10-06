#pragma once
#include <cmath>
#include <numeric>
#include <array>
#include <string>
#include <variant>
#include <functional>
#include "state.hpp"
#include <vector>
using std::array;

// TODO: Rename this to ScreeningMode
enum class ScreeningStrategy {
    traditional,
    equal,
    high,
    improved,
    none
};

std::string to_string(const ScreeningStrategy strategy);

struct PopulationParas {
    int N_H;
    double k1;
    double k2;
    double k3;
    double k4;
    double k_A;
    double f_H;
    double f_A;

    PopulationParas(
        int N_H,
        double k1,
        double k2,
        double k3,
        double k4,
        double k_A,
        double f_H,
        double f_A
    );

    std::string print() const;
};

// Contains all the parameters specific to active screening
struct ActiveScreenParas {
private:
    double value_sensitivityLab;
    double value_specificityLab;
public:
    double sensitivityRDT;
    double specificityRDT;
    double sensitivityWholeAlgorithm;
    double specificityWholeAlgorithm;
    double compliance;
    bool screen_and_treat;
    bool confirm_cases;
    double RelativeSensLabAsymp;

    // These are live calculated based on either the true values given and stored,
    // or by back-calculating from the full algorithm sens/spec and RDT sens/spec
    double specificityLab() const;
    double sensitivityLab() const;

    ActiveScreenParas(
        double sensitivityRDT,
        double specificityRDT,
        double sensitivityLab,
        double specificityLab,
        double sensitivityWholeAlgorithm,
        double specificityWholeAlgorithm,
        double compliance,
        bool screen_and_treat,
        bool confirm_cases,
        double RelativeSensLabAsymp
    );

    array<double,num_pop_classes_screened> turnOut(int num_screened, PopulationParas const& pop, const ScreeningStrategy strategy);

    std::string print() const;
};

struct PassiveParas {
    double d_steep;
    double d_change;
    double eta_H_base;
    double gamma_H_base;
    double eta_H_amp;
    double gamma_H_amp;
    double eta_H_lag;
    double death_rate;

    double eta_H(double time) const;

    double gamma_H(double time) const;

    double u(double time) const;

    PassiveParas(
        double d_steep,
        double d_change,
        double eta_H_base,
        double gamma_H_base,
        double eta_H_amp,
        double gamma_H_amp,
        double eta_H_lag,
        double u
    );

    std::string print() const;
};

struct VectorControlParas;

struct VectorControlDeploymentParas {
    double time;
    enum class VCDeploymentType {
        HISTORIC,
        SCALED_BACK,
        ACTIVE,
        REACTIVE,
        REACTIVE_MULTI,
        REACTIVE_MULTI_ONEOFF
    } type;
    double p_target_die_per_unit;
    double num_units = 1;
    double area_coverage = 1;
    double infection_coverage = 1;

    double effectiveness(const double t, VectorControlParas const& vc_paras) const;
    double getTargetDie(const double t, VectorControlParas const& vc_paras) const;

    std::string print() const;
};

std::string to_string(VectorControlDeploymentParas::VCDeploymentType);

struct VectorControlParas {
    double VC_steep;
    double VC_change;
    std::vector<VectorControlDeploymentParas> historical_VC;
    std::string print() const;
};

struct DynamicParas {
    double meff;
    double r;
    double alpha;
    double p_V;
    double epsilon;
    double sigma_V;
    double mu_V;
    double B_V;
    double xi_V;
    double p_survive;
    double sigma_H;
    double phi_H;
    double omega_H;
    double mu_H;
    double mu_A;
    double omega_IB;
    double omega_IS;
    double p_BS;
    double theta;
    double x;

    DynamicParas(
        double meff,
        double r,
        double alpha,
        double p_V,
        double epsilon,
        double sigma_V,
        double mu_V,
        double B_V,
        double xi_V,
        double p_survive,
        double sigma_H,
        double phi_H,
        double omega_H,
        double mu_H,
        double mu_A,
        double omega_IB,
        double omega_IS,
        double p_BS,
        double theta,
        double x
    );

    std::string print() const;
};

struct OverdispersionParas {
  private:
    enum class OverdispersionType {
        RHO,
        KAPPA
    } overdispersion_type;
    double passive;
    double active;

    OverdispersionParas(OverdispersionType overdispersion_type, double passive, double active);
  public:
    static OverdispersionParas kappa(double kappa_pass, double kappa_act);
    static OverdispersionParas rho(double disp_pass, double disp_act);

    double disp_act(int people_screened_real_scale) const;
    double disp_pass(int population_real_scale) const;

    std::string print() const;
};

struct SamplingParas {
    OverdispersionParas overdispersion;
    double pop_growth_base_year;
    double pop_growth_rate;
    double S1_given_FP;

    double scale_factor(double t) const;
    double scale_model_to_real(double n, double t) const;
    double scale_real_to_model(double n, double t) const;

    SamplingParas(
        OverdispersionParas const& overdispersion,
        double pop_growth_base_year,
        double pop_growth_rate,
        double S1_given_FP
    );

    std::string print() const;
};

struct CurrentParas {
    PopulationParas pop;
    ActiveScreenParas active;
    PassiveParas passive;
    VectorControlParas vector;
    DynamicParas dynamic;
    SamplingParas sampling;

    std::string print() const;
};
