#include "trigger_modifying_effects.hpp"
#include <iterator>
#include <regex>
#include "model.hpp"

using namespace Effects;

// FilteredTriggerList::FilteredTriggerList(
//     std::vector<std::weak_ptr<TimeTrigger>> time_triggers,
//     bool (*time_trigger_predicate)(TimeTrigger, const double, State const&, UnsampledCasesTable const&)
// ) : time_triggers(time_triggers), time_trigger_predicate(time_trigger_predicate) {};
// FilteredTriggerList::FilteredTriggerList(
//     std::vector<std::weak_ptr<CaseTrigger>> case_triggers,
//     bool (*case_trigger_predicate)(CaseTrigger, const double, State const&, UnsampledCasesTable const&)
// ) : case_triggers(case_triggers), case_trigger_predicate(case_trigger_predicate) {};
// FilteredTriggerList::FilteredTriggerList(
//     std::vector<std::weak_ptr<TimeTrigger>> time_triggers,
//     std::vector<std::weak_ptr<CaseTrigger>> case_triggers,
//     bool (*time_trigger_predicate)(TimeTrigger, const double, State const&, UnsampledCasesTable const&),
//     bool (*case_trigger_predicate)(CaseTrigger, const double, State const&, UnsampledCasesTable const&)
// ) : time_triggers(time_triggers), case_triggers(case_triggers), time_trigger_predicate(time_trigger_predicate), case_trigger_predicate(case_trigger_predicate) {};

// std::vector<std::weak_ptr<TimeTrigger>>FilteredTriggerList::evaluate() {
//     std::vector<std::weak_ptr<TimeTrigger>> filtered_triggers {};
//     std::copy_if(time_triggers.begin(),time_triggers.end(),std::back_inserter(filtered_triggers),time_trigger_predicate);
// }

TriggerToggleEffect::TriggerToggleEffect(std::vector<std::weak_ptr<Trigger>> const& targets) : targets(targets) {}

TriggerActivateEffect::TriggerActivateEffect(std::vector<std::weak_ptr<Trigger>> const& targets) : TriggerToggleEffect(targets) {}
void TriggerActivateEffect::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    for (std::weak_ptr<Trigger> target_weak : targets) {
        if (auto target = target_weak.lock()) {
            target->activate();
        } else {
            throw std::string("A trigger tried to activate a deleted trigger.");
        }
    };
}
TriggerActivateEffect::TriggerActivateEffect(std::weak_ptr<Trigger> const& target) : TriggerToggleEffect(std::vector<std::weak_ptr<Trigger>>{target}) {}

std::string TriggerActivateEffect::print() const {
    if (targets.size() == 0) {
        return "Activate no triggers (do nothing)";
    } else {
        std::string out_string = "Activate other triggers: [";
    for (std::weak_ptr<Trigger> target_weak : targets) {
        if (auto target = target_weak.lock()) {
            out_string += target->name + ", ";
        } else {
            throw std::string("A trigger tried to print a deleted trigger.");
        }
    };
        return out_string.substr(0,out_string.size()-2) + "]";
    }
}

TriggerDeactivateEffect::TriggerDeactivateEffect(std::vector<std::weak_ptr<Trigger>> const& targets) : TriggerToggleEffect(targets) {}
void TriggerDeactivateEffect::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    for (std::weak_ptr<Trigger> target_weak : targets) {
        if (auto target = target_weak.lock()) {
            target->deactivate();
        } else {
            throw std::string("A trigger tried to deactivate a deleted trigger.");
        }
    };
}
TriggerDeactivateEffect::TriggerDeactivateEffect(std::weak_ptr<Trigger> const& target) : TriggerToggleEffect(std::vector<std::weak_ptr<Trigger>>{target}) {}

std::string TriggerDeactivateEffect::print() const {
    if (targets.size() == 0) {
        return "Deactivate no triggers (do nothing)";
    } else {
        std::string out_string = "Deactivate other triggers: [";
    for (std::weak_ptr<Trigger> target_weak : targets) {
        if (auto target = target_weak.lock()) {
            out_string += target->name + ", ";
        } else {
            throw std::string("A trigger tried to print a deleted trigger.");
        }
    };
        return out_string.substr(0,out_string.size()-2) + "]";
    }
}

FilteredTriggerToggleEffect::FilteredTriggerToggleEffect(
    std::vector<std::weak_ptr<Trigger>> const& triggers,
    std::function<bool(Trigger const&)> (*predicate_generator)(ModelState const& state, ModelAggregates const& model_aggregates)
) : triggers(triggers), predicate_generator(predicate_generator) {}

void FilteredTriggerActivateEffect::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    std::function<bool(Trigger const&)> predicate = predicate_generator(model_state,model_aggregates);
    for (std::weak_ptr<Trigger> target_weak : triggers) {
        if (auto target = target_weak.lock()) {
            if (predicate(*target)) {
                target->activate();
            }
        } else {
            throw std::string("A trigger tried to activate a deleted trigger.");
        }
    };
}

std::string FilteredTriggerActivateEffect::print() const {
    if (triggers.size() == 0) {
        return "Conditionally activate no triggers (do nothing)";
    } else {
        std::string out_string = "Conditionally activate other triggers: [";
    for (std::weak_ptr<Trigger> target_weak : triggers) {
        if (auto target = target_weak.lock()) {
            out_string += target->name + ", ";
        } else {
            throw std::string("A trigger tried to print a deleted trigger.");
        }
    };
        return out_string.substr(0,out_string.size()-2) + "]";
    }
}

void FilteredTriggerDeactivateEffect::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    std::function<bool(Trigger const&)> predicate = predicate_generator(model_state, model_aggregates);
    for (std::weak_ptr<Trigger> target_weak : triggers) {
        if (auto target = target_weak.lock()) {
            if (predicate(*target)) {
                target->deactivate();
            }
        } else {
            throw std::string("A trigger tried to deactivate a deleted trigger.");
        }
    };
}

std::string FilteredTriggerDeactivateEffect::print() const {
    if (triggers.size() == 0) {
        return "Conditionally deactivate no triggers (do nothing)";
    } else {
        std::string out_string = "Conditionally deactivate other triggers: [";
    for (std::weak_ptr<Trigger> target_weak : triggers) {
        if (auto target = target_weak.lock()) {
            out_string += target->name + ", ";
        } else {
            throw std::string("A trigger tried to print a deleted trigger.");
        }
    };
        return out_string.substr(0,out_string.size()-2) + "]";
    }
}



TimeTriggerMoveEffect::TimeTriggerMoveEffect(
    const std::weak_ptr<TimeTrigger> target_trigger,
    std::vector<double> const& target_times,
    const bool relative,
    const bool by_year
) :
    target_trigger(target_trigger),
    target_times(target_times),
    relative(relative),
    by_year(by_year)
{}
TimeTriggerMoveEffect::TimeTriggerMoveEffect(
    const std::weak_ptr<TimeTrigger> target_trigger,
    std::unique_ptr<SpecialTime>&& target_times,
    const bool relative,
    const bool by_year
) :
    target_trigger(target_trigger),
    target_times(std::move(target_times)),
    relative(relative),
    by_year(by_year)
{}

void TimeTriggerMoveEffect::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    if (auto target = target_trigger.lock()) {
        if (std::holds_alternative<SpecificTimes>(target_times.value)) {
            std::vector<double> resolved_target_times = std::get<SpecificTimes>(target_times.value);
            if (relative) {
                double current_time = model_state.time;
                if (by_year) {
                    current_time = floor(current_time);
                }
                for (double& target_time : resolved_target_times) {
                    target_time += current_time;
                }
            }
            target->times = resolved_target_times;
        } else if (std::holds_alternative<std::unique_ptr<SpecialTime>>(target_times.value)) {



            // This messy looking pair of lines get the SpecialTime pointer from the GenericTime object and tries to cast it to a PeriodTime pointer.
            // std::get is used to get the SpecialTime out of the std::variant. the .get() on the end is unique_ptr::get which gives a raw pointer.
            SpecialTime const* const target_time_as_specialtime_ptr = std::get<std::unique_ptr<SpecialTime>>(target_times.value).get();
            PeriodicTime const* const target_time_as_periodic_ptr = dynamic_cast<PeriodicTime const*>(target_time_as_specialtime_ptr);
            // Check we aren't about to dereference a null pointer. If this is null then the SpecialTime object isn't a PeriodicTime so throw an error.
            if (target_time_as_periodic_ptr == nullptr) {
                // Then the SpecialTime as the target is a kind of SpecialTime other then a periodic time
                if (relative || by_year) {
                    out_stream << std::string("Warning: A trigger tried to use a TimeTriggerMoveEffect using a SpecialTime (other than PeriodicTime) with relative and/or by_year set to true. Please set these to false.\n");
                    out_stream << std::string("Type was: [") + target_time_as_specialtime_ptr->print() + "].\n";
                }

                target->times = target_time_as_specialtime_ptr->clone();

            } else {
                std::unique_ptr<PeriodicTime> resolved_target_time = std::make_unique<PeriodicTime>(*target_time_as_periodic_ptr);

                if (relative) {
                    double current_time = model_state.time;
                    if (by_year) {
                        current_time = floor(current_time);
                    }
                    resolved_target_time->start_time += current_time;
                    resolved_target_time->end_time += current_time;


                    if (std::isnan(resolved_target_time->start_time)) {
                        GeneralTime const& existing_times = target->times;
                        if (std::holds_alternative<std::unique_ptr<SpecialTime>>(existing_times.value)) {
                            // This messy looking pair of lines get the SpecialTime pointer from the GenericTime object and tries to cast it to a PeriodTime pointer.
                            // std::get is used to get the SpecialTime out of the std::variant. the .get() on the end is unique_ptr::get which gives a raw pointer.
                            SpecialTime const* const time_as_specialtime_ptr = std::get<std::unique_ptr<SpecialTime>>(existing_times.value).get();
                            PeriodicTime const* const time_as_periodic_ptr = dynamic_cast<PeriodicTime const*>(time_as_specialtime_ptr);
                            // Check we aren't about to dereference a null pointer. If this is null then the SpecialTime object isn't a PeriodicTime so throw an error.
                            if (time_as_periodic_ptr == nullptr) {
                                throw std::string("A trigger tried to use a TimeTriggerMoveEffect using a PeriodicTime with NaN start time on a time trigger that wasn't already using a PeriodicTime.\n") +
                                "The NaN is meant to preserve the existing value but this doesn't work if there is no existing value.";
                            }
                            resolved_target_time->start_time = time_as_periodic_ptr->start_time;
                        }
                    }
                }

                target->times = GeneralTime(std::move(resolved_target_time));
            }

        } else throw std::string("In theory you should never see this error. TimeTriggerMoveEffect::execute unknown alternative in std::variant target_times");
    } else {
        throw std::string("A trigger tried to move a deleted trigger.");
    }
}

std::string TimeTriggerMoveEffect::print() const {
    if (auto target = target_trigger.lock()) {
        return std::string("Move other trigger ('"+target->name+"') to ") + (relative ? "relative ": "") + (by_year ? "years " : "times ") + "["+target_times.print()+"]";
    } else {
        throw std::string("A move trigger tried to print a deleted trigger.");
    }
}



TriggerAddEffect::TriggerAddEffect(
    const std::weak_ptr<TimeTriggerList> target_time_trigger_list,
    const std::weak_ptr<UnsampledCaseTriggerList> target_case_trigger_list,
    const std::weak_ptr<SampledCaseTriggerList> target_sampled_case_trigger_list,
    const std::function<void(
        ModelState const& model_state,
        ModelAggregates const& model_aggregates,
        TimeTriggerList& target_time_trigger_list,
        UnsampledCaseTriggerList& target_case_trigger_list,
        SampledCaseTriggerList& target_sampled_case_trigger_list
    )> trigger_generating_function,
    std::string const& name
) :
    target_time_trigger_list(target_time_trigger_list),
    target_case_trigger_list(target_case_trigger_list),
    target_sampled_case_trigger_list(target_sampled_case_trigger_list),
    name(name),
    trigger_generating_function(trigger_generating_function)
{}

void TriggerAddEffect::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    auto time_trigger_list = target_time_trigger_list.lock();
    auto case_trigger_list = target_case_trigger_list.lock();
    auto sampled_case_trigger_list = target_sampled_case_trigger_list.lock();
    if (time_trigger_list && case_trigger_list && sampled_case_trigger_list) {
        trigger_generating_function(model_state, model_aggregates, *time_trigger_list, *case_trigger_list, *sampled_case_trigger_list);
    } else {
        throw std::string("A trigger tried to create a trigger in a deleted triggerlist.");
    }
}

std::string TriggerAddEffect::print() const {
    std::string namestr = "";
    if (name.length() > 0) {
        namestr = ": '"+name+"'";
    }
    return std::string("Add new triggers" + namestr);
}

CaseTriggerScope::CaseTriggerScope(
    std::vector<std::shared_ptr<Effect>> effects,
    std::shared_ptr<UnsampledCaseTriggerList> triggers,
    std::vector<std::shared_ptr<Effect>> if_no_cases_effects
) :
    effects(effects),
    triggers(triggers),
    if_no_cases_effects(if_no_cases_effects)
{}

void CaseTriggerScope::execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const {
    UnsampledCases scoped_new_cases(cases.year);
    for (auto it = effects.begin(); it < effects.end(); ++it) {
        Effect const& effect = **it;
        effect.execute(cases, model_state, model_aggregates, out_stream);
    }
    scoped_new_cases += triggers->executeRecursively(cases, model_state, model_aggregates, out_stream);
    cases += scoped_new_cases;

    if (cases.isEmpty()) {
        for (auto it = if_no_cases_effects.begin(); it < if_no_cases_effects.end(); ++it) {
            Effect const& effect = **it;
            effect.execute(cases, model_state, model_aggregates, out_stream);
        }
    }
}

std::string CaseTriggerScope::print() const {
    std::string output = "Effects with scoped case triggers.\nEffects in scope: [\n";
    for (auto const& effect : effects) {
        output += "- " + std::regex_replace(effect->print(),std::regex("\n"),"\n  ") + "\n";
    }
    output += "]\nTriggers applied to scope: [\n";
    for (auto const& trigger : triggers->triggers) {
        output += "- " + std::regex_replace(trigger->print(),std::regex("\n"),"\n  ") + "\n";
    }
    if (if_no_cases_effects.size() > 0) {
        output += "]\nWith effects if no cases are found: [\n";
        for (auto const& effect : if_no_cases_effects) {
            output += "- " + std::regex_replace(effect->print(),std::regex("\n"),"\n  ") + "\n";
        }
    }
    output += "].\n";
    return output;
}
