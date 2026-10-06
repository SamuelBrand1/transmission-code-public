
#include "triggers.hpp"
#include "effects.hpp"
#include "triggerlist.hpp"
#include <vector>
#include <memory>
#include <functional>
#include <utility>

// struct FilteredTriggerList {
//     std::vector<std::weak_ptr<TimeTrigger>> time_triggers;
//     std::vector<std::weak_ptr<CaseTrigger>> case_triggers;
//     bool (*time_trigger_predicate)(TimeTrigger&);
//     bool (*case_trigger_predicate)(CaseTrigger&);
//     FilteredTriggerList(std::vector<std::weak_ptr<TimeTrigger>> time_triggers, bool (*time_trigger_predicate)(TimeTrigger&) = [](TimeTrigger&){return true;});
//     FilteredTriggerList(std::vector<std::weak_ptr<CaseTrigger>> case_triggers, bool (*case_trigger_predicate)(CaseTrigger&) = [](CaseTrigger&){return true;});
//     FilteredTriggerList(
//         std::vector<std::weak_ptr<TimeTrigger>> time_triggers,
//         std::vector<std::weak_ptr<CaseTrigger>> case_triggers,
//         bool (*time_trigger_predicate)(TimeTrigger&) = [](TimeTrigger&){return true;},
//         bool (*case_trigger_predicate)(CaseTrigger&) = [](CaseTrigger&){return true;}
//     );
//     // operator std::vector<std::weak_ptr<TimeTrigger>>();
//     // operator std::vector<std::weak_ptr<CaseTrigger>>();
//     // operator std::vector<std::weak_ptr<Trigger>>();
// };

namespace Effects {

    struct TriggerToggleEffect : Effect {
        std::vector<std::weak_ptr<Trigger>> targets;
        explicit TriggerToggleEffect(std::vector<std::weak_ptr<Trigger>> const& targets);
    };

    struct TriggerActivateEffect : TriggerToggleEffect {
        explicit TriggerActivateEffect(std::vector<std::weak_ptr<Trigger>> const& targets);
        explicit TriggerActivateEffect(std::weak_ptr<Trigger> const& target);
        void execute (UnsampledCases& cases, ModelState& state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        std::string print() const override;
    };

    struct TriggerDeactivateEffect : TriggerToggleEffect {
        explicit TriggerDeactivateEffect(std::vector<std::weak_ptr<Trigger>> const& targets);
        explicit TriggerDeactivateEffect(std::weak_ptr<Trigger> const& target);
        void execute (UnsampledCases& cases, ModelState& state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        std::string print() const override;
    };

    struct FilteredTriggerToggleEffect : Effect {
        std::vector<std::weak_ptr<Trigger>> triggers;
        std::function<bool(Trigger const&)> (*predicate_generator)(ModelState const& state, ModelAggregates const& model_aggregates);
        FilteredTriggerToggleEffect(
            std::vector<std::weak_ptr<Trigger>> const& triggers,
            std::function<bool(Trigger const&)> (*predicate_generator)(ModelState const& state, ModelAggregates const& model_aggregates)
        );
    };

    struct FilteredTriggerActivateEffect : FilteredTriggerToggleEffect {
        using FilteredTriggerToggleEffect::FilteredTriggerToggleEffect;
        void execute (UnsampledCases& cases, ModelState& state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        std::string print() const override;
    };

    struct FilteredTriggerDeactivateEffect : FilteredTriggerToggleEffect {
        using FilteredTriggerToggleEffect::FilteredTriggerToggleEffect;
        void execute (UnsampledCases& cases, ModelState& state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        std::string print() const override;
    };

    struct TimeTriggerMoveEffect : Effect {
        std::weak_ptr<TimeTrigger> target_trigger;
        GeneralTime target_times ;
        bool relative;
        bool by_year;

        TimeTriggerMoveEffect(const std::weak_ptr<TimeTrigger> target_trigger, std::vector<double> const& target_times, const bool relative, const bool by_year);
        TimeTriggerMoveEffect(const std::weak_ptr<TimeTrigger> target_trigger, std::unique_ptr<SpecialTime> && target_time, const bool relative, const bool by_year);

        void execute (UnsampledCases& cases, ModelState& state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        std::string print() const override;
    };

    struct TriggerAddEffect : Effect {
        std::weak_ptr<TimeTriggerList> target_time_trigger_list;
        std::weak_ptr<UnsampledCaseTriggerList> target_case_trigger_list;
        std::weak_ptr<SampledCaseTriggerList> target_sampled_case_trigger_list;
        std::string name;
        std::function<void(
            ModelState const& model_state,
            ModelAggregates const& model_aggregates,
            TimeTriggerList& target_time_trigger_list,
            UnsampledCaseTriggerList& target_case_trigger_list,
            SampledCaseTriggerList& target_sampled_case_trigger_list
        )> trigger_generating_function;

        TriggerAddEffect(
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
            std::string const& name = ""
        );
        void execute (UnsampledCases& cases, ModelState& state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        std::string print() const override;

    };

    struct CaseTriggerScope : Effect {
        std::vector<std::shared_ptr<Effect>> effects;
        std::shared_ptr<UnsampledCaseTriggerList> triggers;
        std::vector<std::shared_ptr<Effect>> if_no_cases_effects;
        void execute(UnsampledCases& cases, ModelState& state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        std::string print() const override;

        CaseTriggerScope(std::vector<std::shared_ptr<Effect>> effects, std::shared_ptr<UnsampledCaseTriggerList> triggers, std::vector<std::shared_ptr<Effect>> if_no_cases_effects = {});
    };

}
