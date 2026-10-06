#pragma once
#include <string>
#include <vector>
#include <memory>
#include <variant>
#include <functional>
#include <optional>
#include "state.hpp"
#include "aggregate.hpp"
#include "paras.hpp"
#include "event_table.hpp"
#include "modelstate.hpp"
#include "conditions.hpp"

struct Effect {
    virtual void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const = 0;
    virtual std::string print() const = 0;
    virtual ~Effect() = default;
};

namespace Effects {
    template<typename TargetType> struct optional_function {
        std::variant<TargetType,std::function<TargetType()>,std::function<TargetType(double time)>> value;
        TargetType get_at_time(double time) const;

        optional_function& operator=(TargetType new_value);
        optional_function(TargetType value);
        optional_function& operator=(std::function<TargetType()> new_value);
        optional_function(std::function<TargetType()> value);
        optional_function& operator=(std::function<TargetType(double time)> new_value);
        optional_function(std::function<TargetType(double time)> value);

        std::string print() const;
    };

    struct Screen : Effect {
        optional_function<int> num_people_screened;
        //int num_people_screened;
        optional_function<ScreeningStrategy> strategy;
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        Screen(optional_function<int> num_people_screened, optional_function<ScreeningStrategy> strategy);
        //Screen(int (*num_people_screened_function)(), ScreeningStrategy strategy);
        std::string print() const override;
    };

    struct VectorControlDeployment : Effect  {
        VectorControlDeploymentParas::VCDeploymentType type;
        double p_target_die;
        double num_units;
        double area_coverage;
        double infection_coverage;
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        explicit VectorControlDeployment(VectorControlDeploymentParas::VCDeploymentType type, double p_target_die, double num_units = 1, double area_coverage = 1, double infection_coverage = 1);
        std::string print() const override;
    };

    struct ScreenAndTreat : Effect {
        bool screen_and_treat;
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        explicit ScreenAndTreat(bool screen_and_treat);
        std::string print() const override;
    };

    struct SensAndSpec : Effect {
        std::optional<double> sensitivity;
        std::optional<double> specificity;
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        SensAndSpec(std::optional<double> sensitivity, std::optional<double> specificity);
        std::string print() const override;
    };

    struct PassiveScale : Effect {
        double multiplier;

        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        explicit PassiveScale(double multiplier);
        std::string print() const override;
    };

    struct PassiveSet : Effect {
        double eta_H_base;
        double gamma_H_base;
        double eta_H_amp;
        double gamma_H_amp;

        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        PassiveSet(double eta_H_base, double gamma_H_base, double eta_H_amp, double gamma_H_amp);
        std::string print() const override;
    };

    struct IfElseEffect : Effect {
        std::shared_ptr<Condition> condition;
        std::vector<std::shared_ptr<Effect>> true_effects;
        std::vector<std::shared_ptr<Effect>> false_effects;

        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        IfElseEffect(std::shared_ptr<Condition> const& condition, std::vector<std::shared_ptr<Effect>> const& true_effects, std::vector<std::shared_ptr<Effect>> const& false_effects);
        std::string print() const override;
    };

    struct SaveRVC : Effect {
        RVCEvent::RVCEventType type;
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        SaveRVC(RVCEvent::RVCEventType type = RVCEvent::RVCEventType::RVC_NEW);
        std::string print() const override;
    };

    struct SavePSEvent : Effect {
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        PSEvent::PSEventType event_type;
        explicit SavePSEvent(PSEvent::PSEventType event_type);
        std::string print() const override;
    };

    struct AddToState : Effect {
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        State state_diff;
        explicit AddToState(State const& state_diff);
        std::string print() const override;
    };

    struct Reimportation : Effect {
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        int num_infections;
        std::array<double,num_pop_classes_screened> prob_pop_class;
        explicit Reimportation(int num_infections, std::array<double,num_pop_classes_screened> prob_pop_class);
        std::string print() const override;
    };

    struct ThrowError : Effect {
        std::string message;
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        explicit ThrowError(std::string const& message);
        std::string print() const override;
    };

    // This is disgusting and horrible but it fixes the issue here. Sadly, speed is winning over code neatness here.
    struct ExecuteAtOtherTime : Effect {
        double execution_time;
        int execution_year;
        std::vector<std::shared_ptr<Effect>> effects;
        void execute(UnsampledCases& cases, ModelState& model_state, ModelAggregates& model_aggregates, std::ostream& out_stream) const override;
        explicit ExecuteAtOtherTime(double execution_time, int execution_year, std::vector<std::shared_ptr<Effect>> effects);
        std::string print() const override;
    };
}
