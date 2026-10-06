#include "effects.hpp"
#include "rng.hpp"
#include <limits>
#include <iostream>
#include <regex>

using namespace Effects;

template <typename TargetType> TargetType optional_function<TargetType>::get_at_time(double time) const {
    if (std::holds_alternative<TargetType>(value)) {
        return std::get<TargetType>(value);
    } else if (std::holds_alternative<std::function<TargetType()>>(value)) {
        return std::get<std::function<TargetType()>>(value)();
    } else if (std::holds_alternative<std::function<TargetType(double)>>(value)) {
        return std::get<std::function<TargetType(double)>>(value)(time);
    } else {
        throw std::string("Reading from undefined optional_function");
    }
}
template <typename TargetType> optional_function<TargetType>& optional_function<TargetType>::operator=(TargetType new_value) { value = new_value; return *this;}
template <typename TargetType> optional_function<TargetType>::optional_function(TargetType value) : value(value) {}

template <typename TargetType> optional_function<TargetType>& optional_function<TargetType>::operator=(std::function<TargetType()> new_value) { value = new_value; return *this;}
template <typename TargetType> optional_function<TargetType>::optional_function(std::function<TargetType()> value) : value(value) {}

template <typename TargetType> optional_function<TargetType>& optional_function<TargetType>::operator=(std::function<TargetType(double time)> new_value) { value = new_value; return *this;}
template <typename TargetType> optional_function<TargetType>::optional_function(std::function<TargetType(double time)> value) : value(value) {}

// We need to instantiate all the types that will be used here so that the compiler compiles all the necessary versions of the template otherwise we'll get linker errors
template struct Effects::optional_function<int>;
template struct Effects::optional_function<double>;
template struct Effects::optional_function<ScreeningStrategy>;

template <typename TargetType> std::string optional_function<TargetType>::print() const {
    if (std::holds_alternative<TargetType>(value)) {
        using std::to_string;
        return to_string(std::get<TargetType>(value));
    } else if (std::holds_alternative<std::function<TargetType()>>(value)) {
        return "Time-independent computed value";
    } else if (std::holds_alternative<std::function<TargetType(double)>>(value)) {
        return "Time-dependent computed value";
    } else {
        throw std::string("Reading from undefined optional_function");
    }
}

void Screen::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {

    // So we don't accidentally give ourselves premature EoI when a screening happens before the dynamics,we'll make sure that if there is infection when we start the year we could this as an infected year even if the screening gets it all.
    if (!model_state.state.isEliminated()) {
        model_aggregates.prevalence_table[model_state.year].Infection = true;
    }

    int num = num_people_screened.get_at_time(model_state.time);
    ScreeningStrategy strat = this->strategy.get_at_time(model_state.time);

    #ifdef DEBUG_PRINT


        out_stream << "Screening " << num <<
        " people with strat " << to_string(strat) <<
        " and spec " <<
        (model_state.paras.active.screen_and_treat ?
            (std::string("Lab: ") + std::to_string(model_state.paras.active.specificityLab()) + " RDT: " + std::to_string(model_state.paras.active.specificityRDT))
        :
            std::to_string(model_state.paras.active.specificityWholeAlgorithm)
        ) << ".\n";
    #endif

    model_aggregates.event_table.add(ScreenEvent(model_state.time,num,strat));

    std::array<double,4> turnOut = model_state.paras.active.turnOut(num,model_state.paras.pop,strat);
    for (size_t i = 0; i < num_pop_classes_screened; ++i) {
        int num_uninfected = model_state.state.S_H[i];
        int num_unused     = model_state.state.R_H[i] + model_state.state.E_H[i];
        int num_infS = model_state.state.IS_H[i];
        int num_inf1 = model_state.state.I1_H[i];
        int num_inf2 = model_state.state.I2_H[i];
        int N_H = num_uninfected + num_unused + num_infS + num_inf1 + num_inf2;

        int num_screened = static_cast<int>(round(turnOut[i] * N_H));

        int num_infS_screened  = rng.ran_hypergeometric(num_infS,
            N_H - num_infS,
            num_screened
        );
        int num_inf1_screened  = rng.ran_hypergeometric(num_inf1,
            N_H - num_inf1 - num_infS,
            num_screened - num_infS_screened
        );
        int num_inf2_screened  = rng.ran_hypergeometric(num_inf2,
            N_H - num_inf2 - num_infS - num_inf1,
            num_screened - num_infS_screened - num_inf1_screened
        );
        int num_uninf_screened = rng.ran_hypergeometric(num_uninfected,
            N_H - num_uninfected - num_infS - num_inf1 - num_inf2,
            num_screened - num_infS_screened - num_inf1_screened - num_inf2_screened
        );

        if (model_state.paras.active.screen_and_treat) {
            int num_TT_trueposS = rng.ran_binomial(model_state.paras.active.sensitivityRDT, num_infS_screened);
            int num_TT_truepos1 = rng.ran_binomial(model_state.paras.active.sensitivityRDT, num_inf1_screened);
            int num_TT_truepos2 = rng.ran_binomial(model_state.paras.active.sensitivityRDT, num_inf2_screened);

            int num_TT_falsepos = rng.ran_binomial(1 - model_state.paras.active.specificityRDT, num_uninf_screened);

            int num_lab_trueposS = rng.ran_binomial(model_state.paras.active.sensitivityLab() * model_state.paras.active.RelativeSensLabAsymp, num_TT_trueposS);
            int num_lab_truepos1 = rng.ran_binomial(model_state.paras.active.sensitivityLab(), num_TT_truepos1);
            int num_lab_truepos2 = rng.ran_binomial(model_state.paras.active.sensitivityLab(), num_TT_truepos2);

            int num_lab_falsepos = rng.ran_binomial(1 - model_state.paras.active.specificityLab(), num_TT_falsepos);

            if (num_TT_falsepos > 0) {
                cases.ActiveTTFP += num_TT_falsepos;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::UNINFECTED,CaseEvent::DetectionType::ACTIVE_UNCONFIRMED,num_TT_falsepos));
            }
            if (num_TT_trueposS > 0) {
                cases.ActiveTTS += num_TT_trueposS;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_S,CaseEvent::DetectionType::ACTIVE_UNCONFIRMED,num_TT_trueposS));
            }
            if (num_TT_truepos1 > 0) {
                cases.ActiveTT1 += num_TT_truepos1;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_1,CaseEvent::DetectionType::ACTIVE_UNCONFIRMED,num_TT_truepos1));
            }
            if (num_TT_truepos2 > 0) {
                cases.ActiveTT2 += num_TT_truepos2;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_2,CaseEvent::DetectionType::ACTIVE_UNCONFIRMED,num_TT_truepos2));
            }
            if (num_lab_falsepos > 0) {
                cases.ActiveFP += num_lab_falsepos;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::UNINFECTED,CaseEvent::DetectionType::ACTIVE_CONFIRMED,num_lab_falsepos));
            }
            if (num_lab_trueposS > 0) {
                cases.ActiveS += num_lab_trueposS;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_S,CaseEvent::DetectionType::ACTIVE_CONFIRMED,num_lab_trueposS));
            }
            if (num_lab_truepos1 > 0) {
                cases.Active1 += num_lab_truepos1;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_1,CaseEvent::DetectionType::ACTIVE_CONFIRMED,num_lab_truepos1));
            }
            if (num_lab_truepos2 > 0) {
                cases.Active2 += num_lab_truepos2;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_2,CaseEvent::DetectionType::ACTIVE_CONFIRMED,num_lab_truepos2));
            }


            // If not screen and treat then num_treated_S = 0
            int num_treated_S = rng.ran_binomial(model_state.paras.active.compliance,num_TT_trueposS);
            int num_treated_1 = rng.ran_binomial(model_state.paras.active.compliance,num_TT_truepos1);
            int num_treated_2 = rng.ran_binomial(model_state.paras.active.compliance,num_TT_truepos2);
            model_state.state.R_H[i]  += num_treated_S + num_treated_1 + num_treated_2;
            model_state.state.IS_H[i] -= num_treated_S;
            model_state.state.I1_H[i] -= num_treated_1;
            model_state.state.I2_H[i] -= num_treated_2;
        } else {
            // If not screen and treat then count asymptomatics with uninfected for false positives.
            // This is based on the assumption that the field confirmation test would be microscopy, and that
            // people in the S category should come up negative on this test (subject to specificity)
            //int num_trueposS = rng.ran_binomial(1 - paras.active.specificityWholeAlgorithm, num_infS_screened);
            int num_truepos1 = rng.ran_binomial(model_state.paras.active.sensitivityWholeAlgorithm, num_inf1_screened);
            int num_truepos2 = rng.ran_binomial(model_state.paras.active.sensitivityWholeAlgorithm, num_inf2_screened);
            int num_falsepos = rng.ran_binomial(1 - model_state.paras.active.specificityWholeAlgorithm, num_uninf_screened);

            //cases.ActiveS += num_trueposS;
            if (num_falsepos > 0) {
                cases.ActiveFP += num_falsepos;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::UNINFECTED,CaseEvent::DetectionType::ACTIVE_CONFIRMED,num_falsepos));
            }
            if (num_truepos1 > 0) {
                cases.Active1 += num_truepos1;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_1,CaseEvent::DetectionType::ACTIVE_CONFIRMED,num_truepos1));
            }
            if (num_truepos2 > 0) {
                cases.Active2 += num_truepos2;
                model_aggregates.event_table.add(CaseEvent(model_state.time,i,CaseEvent::InfectionStage::STAGE_2,CaseEvent::DetectionType::ACTIVE_CONFIRMED,num_truepos2));
            }

            int num_treated_S = 0; // rng.ran_binomial(paras.active.compliance,num_trueposS);
            int num_treated_1 = rng.ran_binomial(model_state.paras.active.compliance,num_truepos1);
            int num_treated_2 = rng.ran_binomial(model_state.paras.active.compliance,num_truepos2);



            model_state.state.R_H[i]  += num_treated_S + num_treated_1 + num_treated_2;
            model_state.state.IS_H[i] -= num_treated_S;
            model_state.state.I1_H[i] -= num_treated_1;
            model_state.state.I2_H[i] -= num_treated_2;
        }

        cases.NumScreened += num_screened;
    }
}

Screen::Screen(optional_function<int> num_people_screened, optional_function<ScreeningStrategy> strategy) : num_people_screened(num_people_screened), strategy(strategy) {}
//Screen::Screen(int (*num_people_screened_function)(), ScreeningStrategy strategy) : num_people_screened(num_people_screened_function), strategy(strategy) {}

std::string Screen::print() const {
    return std::string("Screen: #:") + num_people_screened.print() + " strat: " + strategy.print();
}

void ScreenAndTreat::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    model_state.paras.active.screen_and_treat = screen_and_treat;
}
ScreenAndTreat::ScreenAndTreat(bool screen_and_treat) : screen_and_treat(screen_and_treat) {}

std::string ScreenAndTreat::print() const {
    return std::string("Screen and treat: ") + (screen_and_treat ? "Enable" : "Disable");
}

void SensAndSpec::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    if (sensitivity.has_value())
        model_state.paras.active.sensitivityWholeAlgorithm = sensitivity.value();
    if (specificity.has_value())
    model_state.paras.active.specificityWholeAlgorithm = specificity.value();
}
SensAndSpec::SensAndSpec(std::optional<double> sensitivity, std::optional<double> specificity) : sensitivity(sensitivity), specificity(specificity) {}
std::string SensAndSpec::print() const {
    return std::string("Sensitivity: ")+ (sensitivity.has_value() ? std::to_string(sensitivity.value()) : "Unchanged") + " Specificity: " + (specificity.has_value() ? std::to_string(specificity.value()) : "Unchanged");
}

VectorControlDeployment::VectorControlDeployment(
    VectorControlDeploymentParas::VCDeploymentType type,
    double p_target_die,
    double num_units,
    double area_coverage,
    double infection_coverage
) :
    type(type),
    p_target_die(p_target_die),
    num_units(num_units),
    area_coverage(area_coverage),
    infection_coverage(infection_coverage)
{}

void VectorControlDeployment::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    // Add deployment to state
    model_state.vc_state.addDeployment(VectorControlDeploymentParas{model_state.time,type,p_target_die,num_units,area_coverage,infection_coverage});
    // Save the deployment into the event table
    model_aggregates.event_table.add(VCdeploymentEvent(model_state.time,type,p_target_die,num_units));
    model_state.state.modifyVectorCoverage(area_coverage);
}

std::string VectorControlDeployment::print() const {
    return
        std::string("VC deployment - TargetDie: ") + std::to_string(p_target_die) +
        " Num units: " + std::to_string(num_units);
}


void PassiveScale::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    model_state.paras.passive.eta_H_base *= multiplier;
    model_state.paras.passive.gamma_H_base = model_state.paras.passive.death_rate + (model_state.paras.passive.gamma_H_base-model_state.paras.passive.death_rate) * multiplier;
}

PassiveScale::PassiveScale(double multiplier) : multiplier(multiplier) {}

std::string PassiveScale::print() const {
    return
        std::string("Change PassiveScale: ") + std::to_string(multiplier);
}


void PassiveSet::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    if (!std::isnan(eta_H_base)) model_state.paras.passive.eta_H_base = eta_H_base;
    if (!std::isnan(gamma_H_base)) model_state.paras.passive.gamma_H_base = gamma_H_base;
    if (!std::isnan(eta_H_amp)) model_state.paras.passive.eta_H_amp = eta_H_amp;
    if (!std::isnan(gamma_H_amp)) model_state.paras.passive.gamma_H_amp = gamma_H_amp;
}

PassiveSet::PassiveSet(
    double eta_H_base,
    double gamma_H_base,
    double eta_H_amp,
    double gamma_H_amp
) :
    eta_H_base(eta_H_base),
    gamma_H_base(gamma_H_base),
    eta_H_amp(eta_H_amp),
    gamma_H_amp(gamma_H_amp)
{}

std::string PassiveSet::print() const {
    return std::string("Change Passive. eta:") +
        std::to_string(eta_H_base) + "+" +
        std::to_string(eta_H_amp) + ", gam:" +
        std::to_string(gamma_H_base) + "+" +
        std::to_string(gamma_H_amp);
}

void IfElseEffect::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    if (condition->isMet(model_state,model_aggregates,out_stream)) {
        for (auto it = true_effects.begin(); it < true_effects.end(); ++it) {
            Effect const& effect = **it;
            effect.execute(cases,model_state,model_aggregates,out_stream);
        }
    } else {
        for (auto it = false_effects.begin(); it < false_effects.end(); ++it) {
            Effect const& effect = **it;
            effect.execute(cases,model_state,model_aggregates,out_stream);
        }
    }
}

Effects::IfElseEffect::IfElseEffect(
    std::shared_ptr<Condition> const& condition,
    std::vector<std::shared_ptr<Effect>> const& true_effects,
    std::vector<std::shared_ptr<Effect>> const& false_effects
) :
    condition(condition),
    true_effects(true_effects),
    false_effects(false_effects)
{}

std::string Effects::IfElseEffect::print() const {
    std::string output = std::string("If [\n  ");
    output += std::regex_replace(condition->print(),std::regex("\n"),"\n  ") + ",\n";
    output.replace(output.size()-2,2,"\n] then [ \n");
    for (std::shared_ptr<Effect> effect : true_effects) {
        output += std::string("  ") + std::regex_replace(effect->print(),std::regex("\n"),"\n  ") + ",\n";
    };
    output.replace(output.size()-2,2,"\n] else [ \n");
    for (std::shared_ptr<Effect> effect : false_effects) {
        output += std::string("  ") + std::regex_replace(effect->print(),std::regex("\n"),"\n  ") + ",\n";
    };

    output.replace(output.size()-2,2,"\n]");
    return output;
}

void SaveRVC::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    model_aggregates.event_table.add(RVCEvent(model_state.year+1,type));
}

SaveRVC::SaveRVC(RVCEvent::RVCEventType type) : type(type) {}

std::string SaveRVC::print() const {
    return std::string("Save RVC for next year");
}

void SavePSEvent::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    model_aggregates.event_table.add(PSEvent(model_state.time,event_type));
}

SavePSEvent::SavePSEvent(PSEvent::PSEventType event_type) : event_type(event_type) {}

std::string SavePSEvent::print() const {
    return std::string("Save PS event");
}

void AddToState::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    model_state.state += state_diff;
}
AddToState::AddToState(State const& state_diff) : state_diff(state_diff) {}

std::string AddToState::print() const {
    return std::string("Add to state: ") + state_diff.print();
}

void Reimportation::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {

    // Draw what pop class the new infection(s) come(s) from.
    auto num_per_class_short = rng.ran_multinomial(prob_pop_class, num_infections);

    #ifdef DEBUG_PRINT
        out_stream << "Reimportation probabilities: " << prob_pop_class[0] << "," << prob_pop_class[1] << "," << prob_pop_class[2] << "," << prob_pop_class[3] << "\n";
        out_stream << "Performing reimportation of " << num_infections << " cases. Split as follows: " <<
        num_per_class_short[0] << "," << num_per_class_short[1] << "," << num_per_class_short[2] << "," << num_per_class_short[3] << ".\n";
    #endif

    // Copy the num per class into a longer array so we can use it in the constructor
    std::array<int,num_pop_classes> num_per_class {};
    std::copy(num_per_class_short.begin(),num_per_class_short.end(),num_per_class.begin());

    // Now make a negative copy to remove the people from the S class
    std::array<int,num_pop_classes> num_to_subtract;
    for (size_t i = 0; i < num_pop_classes; ++i) {
        if (num_per_class[i] > model_state.state.S_H[i]) {
            #ifdef DEBUG_PRINT
                out_stream << "Overflow: in S_H[" << i << "]: Requested to remove " << num_per_class[i] << ", but only " << model_state.state.S_H[i] << " susceptibles." << std::endl;
            #endif
            throw std::string("Reimportation would make S_H[")+std::to_string(i)+"] go negative";
        }
        num_to_subtract[i] = -num_per_class[i];
    }

    #ifdef DEBUG_PRINT
        out_stream << "State before reimportation: " << model_state.state.print() << "\n";
    #endif

    model_state.state += State(
        num_to_subtract,
        {},
        {},
        num_per_class,
        {},
        {},
        {},{},{},{},{},{},{},{}
    );
    #ifdef DEBUG_PRINT
        out_stream << "State after reimportation: " << model_state.state.print() << "\n";
    #endif
}
Reimportation::Reimportation(int num_infections, std::array<double,num_pop_classes_screened> prob_pop_class) : num_infections(num_infections), prob_pop_class(prob_pop_class) {};
std::string Reimportation::print() const {
    return std::string("Reimportation of ") + std::to_string(num_infections) + " infections";
};

void ThrowError::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    throw std::string("Error thrown by trigger: ") + message;
}
ThrowError::ThrowError(std::string const& message) : message(message) {}

std::string ThrowError::print() const {
    return std::string("Throw error :") + message;
}

void ExecuteAtOtherTime::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {


    double real_time = model_state.time;
    int real_year = model_state.year;

    #ifdef DEBUG_PRINT
        out_stream << "Executing effects at another time (" << std::to_string(execution_time) << " - real time " << std::to_string(real_time) << ").\n";
    #endif

    model_state.time = execution_time;
    model_state.year = execution_year;

    for (auto it = effects.begin(); it < effects.end(); ++it) {
        Effect const& effect = **it;
        #ifdef DEBUG_PRINT
            out_stream << "Executing effect: " << effect.print() << "\n";
        #endif
        effect.execute(cases,model_state,model_aggregates,out_stream);
    }

    model_state.time = real_time;
    model_state.year = real_year;
}

ExecuteAtOtherTime::ExecuteAtOtherTime(double execution_time, int execution_year, std::vector<std::shared_ptr<Effect>> effects) : execution_time(execution_time), execution_year(execution_year), effects(effects) {}

std::string ExecuteAtOtherTime::print() const {
    std::string output = std::string("Execute triggers at time ") + std::to_string(execution_time) + ": [\n  ";
    for (std::shared_ptr<Effect> effect : effects) {
        output += std::string("  ") + std::regex_replace(effect->print(),std::regex("\n"),"\n  ") + ",\n";
    };
    output.replace(output.size()-2,2,"\n]");
    return output;
}
