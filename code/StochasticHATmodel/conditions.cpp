#include "conditions.hpp"
#include <algorithm>
#include <memory>
#include <regex>
#include <iostream>
#include "triggers.hpp"

bool Condition::isMet(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {
    if (!active) return false;
    return condition(model_state,model_aggregates,out_stream);
}

template<typename T>
inline bool comparison_check(ComparisonType relation, T value, T target) {
    return (
        ((relation == ComparisonType::LESS_THAN || relation == ComparisonType::LESS_THAN_OR_EQUAL) && (value < target)) ||
        ((relation == ComparisonType::LESS_THAN_OR_EQUAL || relation == ComparisonType::EQUAL || relation == ComparisonType::GREATER_THAN_OR_EQUAL) && (value == target)) ||
        ((relation == ComparisonType::GREATER_THAN_OR_EQUAL || relation == ComparisonType::GREATER_THAN) && (value > target))
    );
}

// bool CasesCondition::condition([[maybe_unused]] const double time, [[maybe_unused]] State const& state, CasesTable const& cases) {

//     if (relative_year > 0) throw std::string("Can't read the future");

//     int target_year = static_cast<int>(floor(time)) + relative_year;
//     const Cases cases_in_year = cases[target_year];

//     const int num_cases = cases_in_year.total_active_cases();
//     return (
//         (relation == ComparisonType::LESS_THAN || relation == ComparisonType::LESS_THAN_OR_EQUAL) && (num_cases < target_cases) ||
//         (relation == ComparisonType::LESS_THAN_OR_EQUAL || relation == ComparisonType::EQUAL || relation == ComparisonType::GREATER_THAN_OR_EQUAL) && (num_cases == target_cases) ||
//         (relation == ComparisonType::GREATER_THAN_OR_EQUAL || relation == ComparisonType::GREATER_THAN) && (num_cases > target_cases)
//     );
// }

bool CasesCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {

    int num_cases = 0;
    for (int target_year: years.get_vals(model_state.year)) {
        if (target_year > model_state.year) throw std::string("Can't read the future");

        if (sampled) {
            if (model_aggregates.sampled_cases_table.cases.find(target_year) != model_aggregates.sampled_cases_table.cases.end()) {
                const SampledCases cases_in_year = model_aggregates.sampled_cases_table[target_year];
                num_cases += std::get<SampledCaseDef>(case_defintion).count_cases(cases_in_year);
                #ifdef DEBUG_PRINT
                out_stream << " Year checked (sampled): " << target_year << " with " << std::get<SampledCaseDef>(case_defintion).count_cases(cases_in_year) << " cases.\n";
                #endif
                continue;
            }
        } else {
            if (model_aggregates.cases_table.cases.find(target_year) != model_aggregates.cases_table.cases.end()) {
                const UnsampledCases cases_in_year = model_aggregates.cases_table[target_year];
                num_cases += std::get<UnsampledCaseDef>(case_defintion).count_cases(cases_in_year);
                #ifdef DEBUG_PRINT
                out_stream << " Year checked (unsampled): " << target_year << " with " << std::get<UnsampledCaseDef>(case_defintion).count_cases(cases_in_year) << " cases.\n";
                #endif
                continue;
            }
        }

        // If we can't find that year in the current cases check the historical case table
        auto position_it = std::find(previous_years.begin(),previous_years.end(),target_year);
        if (position_it != previous_years.end()) {
            ptrdiff_t offset = position_it - previous_years.begin();
            num_cases += previous_year_cases[static_cast<size_t>(offset)*num_realisations+model_state.i_realisation];
            #ifdef DEBUG_PRINT
            out_stream << " Historical year checked (" << (sampled ? "sampled" : "unsampled") << "): " << target_year << " with " << previous_year_cases[offset*num_realisations+model_state.i_realisation] << " cases.\n";
            #endif
            continue;
        }

        // If we're looking in a non-existent year then the condition is not met
        throw std::string("CasesCondition: Cannot find year ") + std::to_string(target_year);
    }

    return comparison_check(relation,num_cases,target_cases);
}

std::string CasesCondition::print() const {
    std::string relationString;
    switch (relation)
    {
    case ComparisonType::LESS_THAN:
        relationString = "<";
        break;
    case ComparisonType::LESS_THAN_OR_EQUAL:
        relationString = "<=";
        break;
    case ComparisonType::GREATER_THAN:
        relationString = ">";
        break;
    case ComparisonType::GREATER_THAN_OR_EQUAL:
        relationString = ">=";
        break;
    case ComparisonType::EQUAL:
        relationString = "==";
        break;
    }
    return std::string("Cases: ") + relationString + " " +
    std::to_string(target_cases) + std::visit([](auto&& casedef){return casedef.print();},case_defintion) + " in years " +
    years.print();
}

CasesCondition::CasesCondition(
    bool sampled,
    YearList const& years,
    const ComparisonType relation,
    const int target_cases,
    std::variant<SampledCaseDef,UnsampledCaseDef> const& case_defintion,
    std::vector<int> const& previous_years,
    std::vector<int> const& previous_year_cases,
    const size_t num_realisations
) :
    sampled(sampled),
    years(years),
    relation(relation),
    target_cases(target_cases),
    case_defintion(case_defintion),
    previous_years(previous_years),
    previous_year_cases(previous_year_cases),
    num_realisations(num_realisations)
{}

SampledCasesCondition::SampledCasesCondition(
    YearList const& years,
    const ComparisonType relation,
    const int target_cases,
    SampledCaseDef case_defintion,
    std::vector<int> const& previous_years,
    std::vector<int> const& previous_year_cases,
    const size_t num_realisations
) : CasesCondition(true,years,relation,target_cases,case_defintion,previous_years,previous_year_cases,num_realisations) {}

UnsampledCasesCondition::UnsampledCasesCondition(
    YearList const& years,
    const ComparisonType relation,
    const int target_cases,
    UnsampledCaseDef case_defintion,
    std::vector<int> const& previous_years,
    std::vector<int> const& previous_year_cases,
    const size_t num_realisations
) : CasesCondition(false,years,relation,target_cases,case_defintion,previous_years,previous_year_cases,num_realisations) {}


InfectionsCondition::InfectionsCondition(
    ComparisonType relation,
    int            target_infections,
    bool           count_humans,
    bool           count_asymptomatics,
    bool           count_animals
) :
    relation(relation),
    target_infections(target_infections),
    count_humans(count_humans),
    count_asymptomatics(count_asymptomatics),
    count_animals(count_animals)
{}

bool InfectionsCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {
    const int num_infected = model_state.state.numInfected(count_humans,count_asymptomatics,count_animals);
    return comparison_check(relation,num_infected,target_infections);
}

std::string InfectionsCondition::print() const {
    std::string relationString;
    switch (relation)
    {
    case ComparisonType::LESS_THAN:
        relationString = "<";
        break;
    case ComparisonType::LESS_THAN_OR_EQUAL:
        relationString = "<=";
        break;
    case ComparisonType::GREATER_THAN:
        relationString = ">";
        break;
    case ComparisonType::GREATER_THAN_OR_EQUAL:
        relationString = ">=";
        break;
    case ComparisonType::EQUAL:
        relationString = "==";
        break;
    }
    return std::string("Current infections: ") + relationString + " " + std::to_string(target_infections) + " " +
    (count_humans ? "" : "not ") + "counting symptomatic humans, " +
    (count_asymptomatics ? "" : "not ") + "counting asymptomatic humans, and " +
    (count_animals ? "" : "not ") + "counting animals ";
}


TriggerActiveCondition::TriggerActiveCondition(std::weak_ptr<Trigger> target) : target(target) {};
// TriggerActiveCondition::TriggerActiveCondition(std::shared_ptr<Trigger> target) : target(target) {};
std::string TriggerActiveCondition::print() const {
    if (auto t = target.lock()) {
        return std::string("Trigger is active: ") + t->name;
    } else {
        throw std::string("Trying to print deleted trigger (in TriggerActiveCondition)");
    }
};
bool TriggerActiveCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {
    if (auto t = target.lock()) {
        if (auto time_trigger_ptr = dynamic_cast<TimeTrigger*>(t.get())) {
            return t->active && (time_trigger_ptr->times.includes(model_state.time) || time_trigger_ptr->times.getNextTimeAfter(model_state.time) < std::numeric_limits<double>::infinity());
        };
        return t->active;
    } else {
        throw std::string("Trying to evaluate deleted trigger (in TriggerActiveCondition)");
    }
};


YearCondition::YearCondition(
    ComparisonType relation,
    double         target_time
) :
    relation(relation),
    target_time(target_time)
{}

std::string YearCondition::print() const {
    std::string relationString;
    switch (relation)
    {
    case ComparisonType::LESS_THAN:
        relationString = "<";
        break;
    case ComparisonType::LESS_THAN_OR_EQUAL:
        relationString = "<=";
        break;
    case ComparisonType::GREATER_THAN:
        relationString = ">";
        break;
    case ComparisonType::GREATER_THAN_OR_EQUAL:
        relationString = ">=";
        break;
    case ComparisonType::EQUAL:
        relationString = "==";
        break;
    }
    return std::string("Time: ") + relationString + " " + std::to_string(target_time);
}

bool YearCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {
    double const& time = model_state.time;
    return comparison_check(relation,time,target_time);
}


AndCondition::AndCondition(std::shared_ptr<Condition> condition1,std::shared_ptr<Condition> condition2) : arguments({condition1,condition2}) {}
AndCondition::AndCondition(std::initializer_list<std::shared_ptr<Condition>> conditions) : arguments(conditions) {}
AndCondition::AndCondition(std::vector<std::shared_ptr<Condition>> const& conditions) : arguments(conditions) {}

bool AndCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {
    return std::all_of(
        arguments.begin(),
        arguments.end(),
        [&](std::shared_ptr<Condition> sub_condition) {return sub_condition->isMet(model_state,model_aggregates,out_stream);}
    );
}

std::string AndCondition::print() const {
    std::string output = "All of the following: [\n";
    for (std::shared_ptr<Condition> sub_condition : arguments) {
        output += "  " + std::regex_replace(sub_condition->print(),std::regex("\n"),"\n  ") + ",\n";
    };
    return output.substr(0,output.size() - 2) + "\n]";
}


OrCondition::OrCondition(std::shared_ptr<Condition> condition1,std::shared_ptr<Condition> condition2) : arguments({condition1,condition2}) {}
OrCondition::OrCondition(std::initializer_list<std::shared_ptr<Condition>> conditions) : arguments(conditions) {}
OrCondition::OrCondition(std::vector<std::shared_ptr<Condition>> const& conditions) : arguments(conditions) {}

bool OrCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {
    return std::any_of(
        arguments.begin(),
        arguments.end(),
        [&](std::shared_ptr<Condition> sub_condition) {return sub_condition->isMet(model_state,model_aggregates,out_stream);}
    );
}

std::string OrCondition::print() const {
    std::string output = "Any of the following: [\n";
    for (std::shared_ptr<Condition> sub_condition : arguments) {
        output += "  " + std::regex_replace(sub_condition->print(),std::regex("\n"),"\n  ") + ",\n";
    };
    return output.substr(0,output.size() - 2) + "\n]";
}


NotCondition::NotCondition(std::shared_ptr<Condition> condition) : argument(condition) {}
bool NotCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {
    return !argument->isMet(model_state,model_aggregates,out_stream);
}

std::string NotCondition::print() const {
    return std::string("Not: ") + argument->print();
}

FalseCondition::FalseCondition() {}
std::string FalseCondition::print() const {return "Dummy FALSE condition";}
bool FalseCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {return false;}
TrueCondition::TrueCondition() {}
std::string TrueCondition::print() const {return "Dummy TRUE condition";}
bool TrueCondition::condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) {return true;}
