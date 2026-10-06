#pragma once
#include "modelstate.hpp"
#include "timelist.hpp"
#include <memory>
//gsl_rng_set(generator, time(NULL));


// enum class ConditionType {
//     CASES,
//     INFECTIONS,
//     YEAR,
//     AND,
//     OR,
//     NOT,
//     TRUE,
//     FALSE
// };
enum class ComparisonType {
    LESS_THAN,
    LESS_THAN_OR_EQUAL,
    EQUAL,
    GREATER_THAN_OR_EQUAL,
    GREATER_THAN,
};

struct Trigger;

struct Condition {
private:
    bool active = true;
protected:
    // This method should be defined by subclasses but should not be used directly, instead use "isMet" to check the trigger is active as well
    virtual bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) = 0;
    virtual ~Condition() = default;
public:
    std::string name;
    // ConditionType type;

    bool isMet(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream);
    virtual std::string print() const = 0;
};


// struct CasesCondition : Condition {
// public:
//     const ConditionType type = ConditionType::CASES;
//     int relative_year = 0;
//     int target_cases;
//     ComparisonType relation;
//     bool count_unconfirmed_rdt;
//     std::string print() const;
// protected:
//     bool condition(const double time, State const& state, CasesTable const& cases);
// };

struct CasesCondition : Condition {
public:
    // const ConditionType type = ConditionType::CASES;
    bool sampled;

    YearList years = YearList::relative(0);
    ComparisonType relation;
    int target_cases;
    std::variant<SampledCaseDef,UnsampledCaseDef> case_defintion;

    std::vector<int> previous_years;
    std::vector<int> previous_year_cases;
    size_t num_realisations;

    std::string print() const override;


    protected:
    CasesCondition(bool sampled, YearList const& years, const ComparisonType relation, const int target_cases, std::variant<SampledCaseDef,UnsampledCaseDef> const& case_defintion, std::vector<int> const& previous_years = {}, std::vector<int> const& previous_year_cases = {}, const size_t num_realisations = 1);
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};
struct SampledCasesCondition : CasesCondition {
    SampledCasesCondition(YearList const& years, const ComparisonType relation, const int target_cases, const SampledCaseDef case_definition, std::vector<int> const& previous_years = {}, std::vector<int> const& previous_year_cases = {}, const size_t num_realisations = 1);
};
struct UnsampledCasesCondition : CasesCondition {
    UnsampledCasesCondition(YearList const& years, const ComparisonType relation, const int target_cases, const UnsampledCaseDef case_definition, std::vector<int> const& previous_years = {}, std::vector<int> const& previous_year_cases = {}, const size_t num_realisations = 1);
};

struct InfectionsCondition : Condition {
public:
    // const ConditionType type = ConditionType::INFECTIONS;
    ComparisonType relation;
    int target_infections;

    bool count_humans;
    bool count_asymptomatics;
    bool count_animals;

    InfectionsCondition(
        ComparisonType relation,
        int            target_infections,
        bool           count_humans        = true,
        bool           count_asymptomatics = true,
        bool           count_animals       = false
    );
    std::string print() const override;

protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};

struct YearCondition : Condition {
public:
    // const ConditionType type = ConditionType::YEAR;
    ComparisonType relation;
    double target_time;

    YearCondition(
      ComparisonType relation,
      double         target_time
    );

    std::string print() const override;

protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};

struct TriggerActiveCondition : Condition {
public:
    std::weak_ptr<Trigger> target;

    explicit TriggerActiveCondition(
        std::weak_ptr<Trigger> target
    );
    // explicit TriggerActiveCondition(
    //     std::shared_ptr<Trigger> target
    // );
    std::string print() const override;
protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};

struct AndCondition : Condition {
public:
    // const ConditionType type = ConditionType::AND;
    std::vector<std::shared_ptr<Condition>> arguments;

    AndCondition(std::shared_ptr<Condition> condition1,std::shared_ptr<Condition> condition2);
    explicit AndCondition(std::initializer_list<std::shared_ptr<Condition>> conditions);
    explicit AndCondition(std::vector<std::shared_ptr<Condition>> const& conditions);

    std::string print() const override;

protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};

struct OrCondition : Condition {
public:
    // const ConditionType type = ConditionType::OR;

    std::vector<std::shared_ptr<Condition>> arguments;

    OrCondition(std::shared_ptr<Condition> condition1,std::shared_ptr<Condition> condition2);
    explicit OrCondition(std::initializer_list<std::shared_ptr<Condition>> conditions);
    explicit OrCondition(std::vector<std::shared_ptr<Condition>> const& conditions);

    std::string print() const override;

protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};

struct NotCondition : Condition {
public:
    // const ConditionType type = ConditionType::NOT;

    std::shared_ptr<Condition> argument;

    explicit NotCondition(std::shared_ptr<Condition> condition);

    std::string print() const override;

protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};

struct FalseCondition : Condition {
    // const ConditionType type = ConditionType::FALSE;

    FalseCondition();

    std::string print() const override;
protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};

struct TrueCondition : Condition {
    // const ConditionType type = ConditionType::TRUE;

    TrueCondition();

    std::string print() const override;
protected:
    bool condition(ModelState const& model_state, ModelAggregates const& model_aggregates, std::ostream& out_stream) override;
};
