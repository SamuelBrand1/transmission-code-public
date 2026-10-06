#pragma once
#include "aggregate.hpp"
#include "ic_container.hpp"
#include "paras.hpp"
#include "state.hpp"
#include "triggerlist.hpp"
#include "triggers.hpp"
#include "rng.hpp"
#include "modelstate.hpp"
#include <time.h>
#include <iostream>

struct ModelInstance {
    const CurrentParas start_paras;
    const ICcontainer  initial_conditions;
    const double       start_time;
    const double       end_time;
    const size_t       num_realisations;
    const double       tau;
    const bool         legacy_annual_passive_values;
    const long         seed;
    const int          base_salt;
    const bool         reproducible_method;
    const bool         fast_forward_after_no_infection;
    const RNG_Factory  rng;
    const std::shared_ptr<TimeTriggerList> time_triggers;
    const std::shared_ptr<UnsampledCaseTriggerList> case_triggers;
    const std::shared_ptr<SampledCaseTriggerList> sampled_case_triggers;
    std::ostream& out_stream;
    ModelState*        state_ptr;
    ModelAggregates*   agg_ptr;
  public:
    std::vector<UnsampledCasesTable> cases_outputs;
    std::vector<SampledCasesTable> sampled_cases_outputs;
    std::vector<PrevalenceTable> prevalence_outputs;
    std::vector<EventTable> event_outputs;
    std::vector<std::vector<std::pair<double,State>>> state_outputs;

    void run();

    void reset();

    ModelInstance(
        CurrentParas    const& start_paras,
        ICcontainer     const& initial_conditions,
        double          const  start_time,
        double          const  end_time,
        size_t          const  num_realisations,
        double          const  tau,
        bool            const  legacy_annual_passive_values,
        long            const  seed,
        int             const  base_salt,
        bool            const  reproducible_method,
        bool            const  fast_forward_after_no_infection,
        RNG_Factory     const& rng,
        std::shared_ptr<TimeTriggerList>        const& time_triggers,
        std::shared_ptr<UnsampledCaseTriggerList>        const& case_triggers,
        std::shared_ptr<SampledCaseTriggerList> const& sampled_case_triggers,
        std::ostream         & out_stream
    );
};

void simulate_dynamics(
    double        const& start_time,
    double             & end_time,
    double               overrun_time,
    double        const& tau,
    ModelInstance const& model_instance,
    int                    const& Salt,
    bool                   const& reproducible_method
);
