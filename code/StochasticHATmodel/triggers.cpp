#include <string>
#include <algorithm>
#include <iterator>
#include <vector>
#include <cmath>
#include <algorithm>
#include <regex>
#include "triggers.hpp"
#include "rng.hpp"
#include "conditions.hpp"
#include <iostream>

void Trigger::activate() const {
    active = true;
}
void Trigger::deactivate() const {
    active = false;
}

UnsampledCases Trigger::execute(ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) {

    if (!active) return UnsampledCases(model_state.year);

    bool conditions_met = std::all_of(
        conditions.begin(),
        conditions.end(),
        [&](std::shared_ptr<Condition> condition) {return condition->isMet(model_state,model_aggregates,out_stream);}
    );

    if (!conditions_met) return UnsampledCases(model_state.year);
    UnsampledCases new_cases(model_state.year);

    #ifdef DEBUG_PRINT
    out_stream << "<Executing trigger: "+name+" at time " << model_state.time << ">\n";
    #endif

    for (auto it = effects.begin(); it < effects.end(); ++it) {
        Effect const& effect = **it;
        effect.execute(new_cases,model_state,model_aggregates, out_stream);
    }

    if (run_once) active = false;

    return new_cases;
}

Trigger::Trigger(
    std::string const& name,
    Priority priority,
    bool active,
    bool run_once,
    std::vector<std::shared_ptr<Condition>> const& conditions,
    std::vector<std::shared_ptr<Effect>> const& effects
) : name(name), conditions(conditions), effects(effects), priority(priority), active_by_default(active), active(active), run_once(run_once) {}

std::string Trigger::print(bool detailed) const {
    std::string output = std::string(active ? "Active" : "Inactive") + std::string(run_once ? " single-run" : "") + " trigger: '"+name+"'\n";
    if (detailed) {
        output += "Conditions: [ \n";
        for (std::shared_ptr<Condition> condition : conditions) {
            output += std::string("  ") + std::regex_replace(condition->print(),std::regex("\n"),"\n  ") + ",\n";
        };
        //output = output.substr(0,output.size() - 2) + "\n]\nEffects: [ \n";
        output.replace(output.size()-2,2,"\n]\nEffects: [ \n");
        for (std::shared_ptr<Effect> effect : effects) {
            output += std::string("  ") + std::regex_replace(effect->print(),std::regex("\n"),"\n  ") + ",\n";
        };
        // output = output.substr(0,output.size() - 2) + "\n]";
        output.replace(output.size()-2,2,"\n]");

    }
    return output;
}

void Trigger::reset() const {
    active = active_by_default;
}

TimeTrigger::TimeTrigger() :
    Trigger::Trigger("[Unitialised TimeTrigger]",Priority::AFFECT_STATE,true,false,{},{std::make_shared<Effects::ThrowError>("Tried to execute uninitialised time trigger.")}),
    times(-std::numeric_limits<double>::infinity())
{}
TimeTrigger::TimeTrigger(
    std::string const& name,
    GeneralTime && time,
    Priority priority,
    bool active,
    bool run_once,
    std::vector<std::shared_ptr<Condition>> const& conditions,
    std::vector<std::shared_ptr<Effect>> const& effects
) : Trigger::Trigger(name,priority,active,run_once,conditions,effects), times(std::move(time)) {}

std::string TimeTrigger::print(bool detailed) const {
    return std::string("At time(s) ") + times.print() + ":\n" + Trigger::print(detailed);
}
template <typename Cases>
CaseTrigger<Cases>::CaseTrigger() :
    Trigger::Trigger("[Unitialised CaseTrigger]",Priority::AFFECT_STATE,true,false,{},{std::make_shared<Effects::ThrowError>("Tried to execute uninitialised case trigger.")}),
    case_definition(CaseDef<Cases>::none()),run_multiple_times_for_multiple_cases(false)
{}
template <typename Cases>
CaseTrigger<Cases>::CaseTrigger(
    std::string const& name,

    CaseDef<Cases> case_definition,

    bool run_multiple_times_for_multiple_cases,

    Priority priority,

    bool active,
    bool run_once,
    std::vector<std::shared_ptr<Condition>> const& conditions,
    std::vector<std::shared_ptr<Effect>> const& effects
) :
    Trigger::Trigger(name,priority,active,run_once,conditions,effects),
    case_definition(case_definition),
    run_multiple_times_for_multiple_cases(run_multiple_times_for_multiple_cases)
{}

template <typename Cases> UnsampledCases CaseTrigger<Cases>::execute(Cases const& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) {

    UnsampledCases output_cases = UnsampledCases(cases.year);

    int num_cases = case_definition.count_cases(cases);

    #ifdef DEBUG_PRINT
    if (num_cases) out_stream << "Cases: " << num_cases << " split: |A1:" << cases.Active1 << ";A2:" << cases.Active2 << ";AFP:" << cases.ActiveFP << ";AS:" << cases.ActiveS << ";TT(x4):" << cases.ActiveTT1 << ";" << cases.ActiveTT2 << ";" << cases.ActiveTTFP << ";" << cases.ActiveTTS << ";P1:" << cases.Passive1 << ";P2:" << cases.Passive2 <<"\n";
    #endif

    // If we're only running once then restrict the number of time to run to [0,1]
    if (!run_multiple_times_for_multiple_cases) num_cases = static_cast<int>(num_cases > 0);

    for (int i = 0; i < num_cases; ++i) {
        output_cases += Trigger::execute(model_state, model_aggregates, out_stream);
    }

    return output_cases;
}

// template UnsampledCases CaseTrigger::execute<UnsampledCases>(UnsampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream);
// template UnsampledCases CaseTrigger::execute<SampledCases>(SampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream);

template <class Cases>
std::string CaseTrigger<Cases>::print(bool detailed) const {


    if (run_multiple_times_for_multiple_cases) {
        return std::string("For every ") + case_definition.print() + " case:\n" + Trigger::print(detailed);
    } else {
        return std::string("Every time one or more ") + case_definition.print() + " cases are detected:\n" + Trigger::print(detailed);
    }
}

template struct CaseTrigger<UnsampledCases>;
template struct CaseTrigger<SampledCases>;
