#pragma once
#include <string>
#include <vector>
#include <memory>
#include <variant>
#include "state.hpp"
#include "aggregate.hpp"
#include "paras.hpp"
#include "effects.hpp"
#include "special_time.hpp"
#include "modelstate.hpp"

enum class Priority {
    PRE_PRE_ACTIVATE_TRIGGERS,
    PRE_ACTIVATE_TRIGGERS,
    ACTIVATE_TRIGGERS,
    TEMPORARY_PARAM_PERIOD_END,
    TEMPORARY_PARAM_PERIOD_START,
    ADJUST_PARAMS_PERMANENT,
    AFFECT_STATE,
    POST_STATE_CHANGE
};

struct Trigger {
    std::string name;
    bool persist_on_reset = false;

    std::vector<std::shared_ptr<Condition>> conditions {};
    std::vector<std::shared_ptr<Effect>> effects {};

    Priority priority;
    bool active_by_default;
    mutable bool active;
    bool run_once;

    void activate() const;
    void deactivate() const;

    UnsampledCases execute(ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream);

    Trigger(
        std::string const& name,
        Priority priority,
        bool active = true,
        bool run_once = false,
        std::vector<std::shared_ptr<Condition>> const& conditions = {},
        std::vector<std::shared_ptr<Effect>> const& effects = {}
    );

    void reset() const;

    virtual std::string print(bool detailed = true) const = 0;
    virtual ~Trigger() = default;
};

struct TimeTrigger : Trigger {
    GeneralTime times;

    TimeTrigger();
    explicit TimeTrigger(
        std::string const& name,
        GeneralTime&& time = std::vector<double>{-std::numeric_limits<double>::infinity()},
        Priority priority = Priority::AFFECT_STATE,
        bool active = true,
        bool run_once = false,
        std::vector<std::shared_ptr<Condition>> const& conditions = {},
        std::vector<std::shared_ptr<Effect>> const& effects = {}
    );

    std::string print(bool detailed = true) const override;
};

template <class Cases>
struct CaseTrigger : Trigger {

    CaseDef<Cases> case_definition;

    bool run_multiple_times_for_multiple_cases;

    UnsampledCases execute(Cases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream);

    CaseTrigger();
    explicit CaseTrigger(
        std::string const& name,

        CaseDef<Cases> case_definition,

        bool run_multiple_times_for_multiple_cases = true,

        Priority priority = Priority::AFFECT_STATE,

        bool active = true,
        bool run_once = false,
        std::vector<std::shared_ptr<Condition>> const& conditions = {},
        std::vector<std::shared_ptr<Effect>> const& effects = {}
    );

    std::string print(bool detailed = true) const override;
};

using UnsampledCaseTrigger = CaseTrigger<UnsampledCases>;
using SampledCaseTrigger = CaseTrigger<SampledCases>;
