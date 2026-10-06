#include "paras.hpp"
#include <limits>
#include <iostream>



std::string to_string(const ScreeningStrategy strategy) {
    switch (strategy) {
    case ScreeningStrategy::traditional:
        return "Traditional";
        break;
    case ScreeningStrategy::high:
        return "High";
        break;
    case ScreeningStrategy::improved:
        return "Improved";
        break;
    case ScreeningStrategy::none:
        return "None";
        break;
    case ScreeningStrategy::equal:
        return "Equal";
        break;
    default:
        throw std::string("Unknown Screening Strategy!");
    }
}

PopulationParas::PopulationParas(
    int N_H,
    double k1,
    double k2,
    double k3,
    double k4,
    double k_A,
    double f_H,
    double f_A
) :
    N_H(N_H), k1(k1), k2(k2), k3(k3), k4(k4), k_A(k_A), f_H(f_H), f_A(f_A)
{}

std::string PopulationParas::print() const {
    return
        std::string("N_H:") + std::to_string(N_H) + std::string(", ") +
        std::string("k1:") + std::to_string(k1) + std::string(", ") +
        std::string("k2:") + std::to_string(k2) + std::string(", ") +
        std::string("k3:") + std::to_string(k3) + std::string(", ") +
        std::string("k4:") + std::to_string(k4) + std::string(", ") +
        std::string("k_A:") + std::to_string(k_A) + std::string(", ") +
        std::string("f_H:") + std::to_string(f_H) + std::string(", ") +
        std::string("f_A:") + std::to_string(f_A) + std::string("; ");
}

ActiveScreenParas::ActiveScreenParas(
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
) :
    value_sensitivityLab(sensitivityLab),
    value_specificityLab(specificityLab),
    sensitivityRDT(sensitivityRDT),
    specificityRDT(specificityRDT),
    sensitivityWholeAlgorithm(sensitivityWholeAlgorithm),
    specificityWholeAlgorithm(specificityWholeAlgorithm),
    compliance(compliance),
    screen_and_treat(screen_and_treat),
    confirm_cases(confirm_cases),
    RelativeSensLabAsymp(RelativeSensLabAsymp)
{}

array<double,num_pop_classes_screened> ActiveScreenParas::turnOut(int num_screened, PopulationParas const& pop, const ScreeningStrategy strategy) {

    std::array<double,num_pop_classes_screened> turnOut = {0,0,0,0};
    switch (strategy) {
        case ScreeningStrategy::traditional:
        {
            double Nparticipant = pop.N_H * (pop.k1 + pop.k2);
            turnOut[0] = num_screened / Nparticipant;
            turnOut[1] = turnOut[0];
        }
        break;
        case ScreeningStrategy::equal:
        {
            turnOut[0] = turnOut[1] = turnOut[2] = turnOut[3] = num_screened / pop.N_H;
        }
        break;
        case ScreeningStrategy::high:
        {
            turnOut[0] = std::max((num_screened / pop.N_H - pop.k4) / (pop.k1 + pop.k2),0.);
            turnOut[1] = turnOut[0];
            turnOut[2] = 0;
            turnOut[3] = std::min(num_screened / pop.N_H / pop.k4,1.);
        }
        break;
        case ScreeningStrategy::improved:
        {
            turnOut[0] = turnOut[1] = num_screened / pop.N_H / (pop.k1 + pop.k2 + 0.5 * pop.k3 + 0.5 * pop.k4);
            turnOut[2] = turnOut[3] = 0.5 * num_screened / pop.N_H / (pop.k1 + pop.k2 + 0.5 * pop.k3 + 0.5 * pop.k4);
        }
        break;
        case ScreeningStrategy::none:
        {
            turnOut[0] = turnOut[1] = turnOut[2] = turnOut[3] = 0;
        }
        break;
    }

    return turnOut;
}

std::string ActiveScreenParas::print() const {
    return
        std::string("seRDT:") + std::to_string(sensitivityRDT) + std::string(", ") +
        std::string("seLab:") + std::to_string(value_sensitivityLab) + std::string(", ") +
        std::string("sens:") + std::to_string(sensitivityWholeAlgorithm) + std::string(", ") +
        std::string("spRDT:") + std::to_string(specificityRDT) + std::string(", ") +
        std::string("spLab:") + std::to_string(value_specificityLab) + std::string(", ") +
        std::string("spec:") + std::to_string(specificityWholeAlgorithm) + std::string(", ") +
        std::string("comp:") + std::to_string(compliance) + std::string(", ") +
        (screen_and_treat ? "ST, " : "no ST, ") +
        (confirm_cases ? "Conf., " : "no Conf., ") +
        std::string("RelativeSensLabAsymp:") + std::to_string(RelativeSensLabAsymp) + std::string(";");
}

double ActiveScreenParas::specificityLab() const {
    if (!confirm_cases) return 0;
    if (std::isnan(value_specificityLab)) {
        return (1 - (1-specificityWholeAlgorithm)/(1-specificityRDT));
    } else {
        return value_specificityLab;
    }
}

double ActiveScreenParas::sensitivityLab() const {
    if (!confirm_cases) return 1;
    if (std::isnan(value_sensitivityLab)) {
        return (sensitivityWholeAlgorithm)/(sensitivityRDT);
    } else {
        return value_sensitivityLab;
    }
}


double PassiveParas::eta_H(double time) const {
    return eta_H_base * (
        1 + eta_H_amp / (1 + exp(
            -d_steep * (time - (d_change+eta_H_lag))
        ))
    );
}

double PassiveParas::gamma_H(double time) const {
    return gamma_H_base * (
        1 + gamma_H_amp / (1 + exp(
            -d_steep * (time - (d_change))
        ))
    );
}

PassiveParas::PassiveParas(
    double d_steep,
    double d_change,
    double eta_H_base,
    double gamma_H_base,
    double eta_H_amp,
    double gamma_H_amp,
    double eta_H_lag,
    double u
) :
    d_steep(d_steep),
    d_change(d_change),
    eta_H_base(eta_H_base),
    gamma_H_base(gamma_H_base),
    eta_H_amp(eta_H_amp),
    gamma_H_amp(gamma_H_amp),
    eta_H_lag(eta_H_lag),
    death_rate((1-u) * gamma_H_base)
{}

double PassiveParas::u(double time) const {
    return 1 - death_rate / gamma_H(time);
}

std::string PassiveParas::print() const {
    return
        std::string("d_s:") + std::to_string(d_steep) + std::string(", ") +
        std::string("d_c:") + std::to_string(d_change) + std::string(", ") +
        std::string("e_H:") + std::to_string(eta_H_base) + std::string(", ") +
        std::string("e_Ha:") + std::to_string(eta_H_amp) + std::string(", ") +
        std::string("g_H:") + std::to_string(gamma_H_base) + std::string(", ") +
        std::string("g_Ha:") + std::to_string(gamma_H_amp) + std::string(", ") +
        std::string("lag:") + std::to_string(eta_H_lag) + std::string(", ") +
        std::string("death:") + std::to_string(death_rate) + std::string(" (") +
        std::string("u_0:") + std::to_string(u(-std::numeric_limits<double>::infinity())) + std::string(", ") +
        std::string("u_2000:") + std::to_string(u(2000)) + std::string(", ") +
        std::string("u_2010:") + std::to_string(u(2010)) + std::string(", ") +
        std::string("u_2020:") + std::to_string(u(2020)) + std::string(", ") +
        std::string("u_2030:") + std::to_string(u(2030)) + std::string(", ") +
        std::string("u_2040:") + std::to_string(u(2040)) + std::string(");");
}

std::string VectorControlParas::print() const {
    return
        std::string("steep:") + std::to_string(VC_steep) + std::string(", ") +
        std::string("change:") + std::to_string(VC_change) + std::string(", ") +
        std::string("historical: ") + std::to_string(historical_VC.size()) + std::string(" deployments;");
}

double VectorControlDeploymentParas::effectiveness(const double time_now, VectorControlParas const& vc_paras) const {
    double time_since_deployment = time_now - this->time;
    if (time_since_deployment < 0) return 0;

    auto sigmf = [](const double x, const double width, const double centre) {
        return 1 / (1 + std::exp(width * (centre - x)));
    };

    return (1 - sigmf(time_since_deployment,vc_paras.VC_steep,vc_paras.VC_change));
}

double VectorControlDeploymentParas::getTargetDie(const double time_now, VectorControlParas const& vc_paras) const {
    return effectiveness(time_now, vc_paras) * p_target_die_per_unit * num_units;
}

std::string VectorControlDeploymentParas::print() const {
    return
        std::string("[die:") + std::to_string(p_target_die_per_unit) + std::string(", ") +
        std::string("units:") + std::to_string(num_units) + std::string(", ") +
        std::string("time:") + std::to_string(time) + std::string("]");
}

std::string to_string(VectorControlDeploymentParas::VCDeploymentType type) {
    switch (type) {
        case VectorControlDeploymentParas::VCDeploymentType::ACTIVE:
        return "active";
        case VectorControlDeploymentParas::VCDeploymentType::HISTORIC:
        return "historic";
        case VectorControlDeploymentParas::VCDeploymentType::REACTIVE:
        return "reactive";
        case VectorControlDeploymentParas::VCDeploymentType::REACTIVE_MULTI:
        return "reactive_multi";
        case VectorControlDeploymentParas::VCDeploymentType::REACTIVE_MULTI_ONEOFF:
        return "reactive_multi_oneoff";
        case VectorControlDeploymentParas::VCDeploymentType::SCALED_BACK:
        return "scaled_back";
    }
    throw std::string("Unknown VCDeploymentType");
}

DynamicParas::DynamicParas(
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
) :
    meff(meff),
    r(r),
    alpha(alpha),
    p_V(p_V),
    epsilon(epsilon),
    sigma_V(sigma_V),
    mu_V(mu_V),
    B_V(B_V),
    xi_V(xi_V),
    p_survive(p_survive),
    sigma_H(sigma_H),
    phi_H(phi_H),
    omega_H(omega_H),
    mu_H(mu_H),
    mu_A(mu_A),
    omega_IB(omega_IB),
    omega_IS(omega_IS),
    p_BS(p_BS),
    theta(theta),
    x(x)
{}

std::string DynamicParas::print() const {
    return
        std::string("meff:") + std::to_string(meff) + std::string(", ") +
        std::string("r:") + std::to_string(r) + std::string(", ") +
        std::string("alpha:") + std::to_string(alpha) + std::string(", ") +
        std::string("p_V:") + std::to_string(p_V) + std::string(", ") +
        std::string("eps:") + std::to_string(epsilon) + std::string(", ") +
        std::string("sig_V:") + std::to_string(sigma_V) + std::string(", ") +
        std::string("mu_V:") + std::to_string(mu_V) + std::string(", ") +
        std::string("B_V:") + std::to_string(B_V) + std::string(", ") +
        std::string("xi_V:") + std::to_string(xi_V) + std::string(", ") +
        std::string("p_surv:") + std::to_string(p_survive) + std::string(", ") +
        std::string("sig_H:") + std::to_string(sigma_H) + std::string(", ") +
        std::string("phi_H:") + std::to_string(phi_H) + std::string(", ") +
        std::string("o_H:") + std::to_string(omega_H) + std::string(", ") +
        std::string("mu_H:") + std::to_string(mu_H) + std::string(", ") +
        std::string("mu_A:") + std::to_string(mu_A) + std::string(", (") +
        std::string("o_IB:") + std::to_string(omega_IB) + std::string(", ") +
        std::string("o_IS:") + std::to_string(omega_IS) + std::string(", ") +
        std::string("p_BS:") + std::to_string(p_BS) + std::string(", ") +
        std::string("theta:") + std::to_string(theta) + std::string(", ") +
        std::string("x:") + std::to_string(x) + std::string(");");
}

OverdispersionParas::OverdispersionParas(OverdispersionType overdispersion_type, double passive, double active) : overdispersion_type(overdispersion_type), passive(passive), active(active) {}
OverdispersionParas OverdispersionParas::kappa(double kappa_pass, double kappa_act) {
    return OverdispersionParas(OverdispersionType::KAPPA,kappa_pass,kappa_act);
}
OverdispersionParas OverdispersionParas::rho(double disp_pass, double disp_act) {
    return OverdispersionParas(OverdispersionType::RHO,disp_pass,disp_act);
}


double OverdispersionParas::disp_act(int people_screened_real_scale) const {
    switch (overdispersion_type) {

      case OverdispersionType::KAPPA:
        if (active > people_screened_real_scale) {
            std::cerr << std::string("The active kappa overdispersion is greater than the number of people screened. This means that rho>1, which is outside the range of valid parameters for the BetaBinomial. This usually happens if either kappa is exceptionally large or the number of people screened is exceptionally small. Rho has been set to 1 (maximum dispersion - perfect correlation between bernoulli draws in the binomial).");
            return 1;
            throw std::runtime_error("The active kappa overdispersion is greater than the number of people screened. This means that rho>1, which is outside the range of valid parameters for the BetaBinomial. This usually happens if either kappa is exceptionally large or the number of people screened is exceptionally small.");
        }
        return (active - 1)/(people_screened_real_scale - 1);

      case OverdispersionType::RHO:
        return active;

      default:
        throw(std::string("Unknown overdispersion type"));
    }
}
double OverdispersionParas::disp_pass(int population_real_scale) const {
    switch (overdispersion_type) {

      case OverdispersionType::KAPPA:
        if (passive > population_real_scale) {
            std::cerr << std::string("The passive kappa overdispersion is greater than the population. This means that rho>1, which is outside the range of valid parameters for the BetaBinomial. This usually happens if either kappa is exceptionally large or the population is exceptionally small. Rho has been set to 1 (maximum dispersion - perfect correlation between bernoulli draws in the binomial).");
            return 1;
            throw std::runtime_error("The passive kappa overdispersion is greater than the population. This means that rho>1, which is outside the range of valid parameters for the BetaBinomial.");
        }
        return (passive - 1)/(population_real_scale - 1);

      case OverdispersionType::RHO:
        return passive;

      default:
        throw(std::string("Unknown overdispersion type"));
    }
}

std::string OverdispersionParas::print() const {
    switch (overdispersion_type) {

      case OverdispersionType::KAPPA:
        return std::string("[kappa_pass:") + std::to_string(passive) + std::string(",kappa_act:") + std::to_string(active) + std::string("]");

      case OverdispersionType::RHO:
        return std::string("[disp_pass:") + std::to_string(passive) + std::string(",disp_act:") + std::to_string(active) + std::string("]");

      default:
        throw(std::string("Unknown overdispersion type"));
    }
}



SamplingParas::SamplingParas(
    OverdispersionParas const& overdispersion,
    double pop_growth_base_year,
    double pop_growth_rate,
    double S1_given_FP
) :
    overdispersion(overdispersion),
    pop_growth_base_year(pop_growth_base_year),
    pop_growth_rate(pop_growth_rate),
    S1_given_FP(S1_given_FP)
{}

double SamplingParas::scale_factor(double t) const {
    return pow(pop_growth_rate,t-pop_growth_base_year);
}

double SamplingParas::scale_model_to_real(double n, double t) const {
    return n * scale_factor(t);
}

double SamplingParas::scale_real_to_model(double n, double t) const {
    return n / scale_factor(t);
}

std::string SamplingParas::print() const {
    return
        std::string("[overdispersion:") + overdispersion.print() + std::string(", ") +
        std::string("pop_growth_base_year:") + std::to_string(pop_growth_base_year) + std::string(", ") +
        std::string("pop_growth_rate:") + std::to_string(pop_growth_rate) + std::string(", ") +
        std::string("S1_given_FP:") + std::to_string(S1_given_FP) + std::string("];");
}

std::string CurrentParas::print() const {
    return std::string("__________\n> ") +
    pop.print() + "\n> " +
    active.print() + "\n> " +
    passive.print() + "\n> " +
    vector.print() + "\n> " +
    dynamic.print() + "\n> " +
    sampling.print() + "\n^^^^^^^^^^";
}
