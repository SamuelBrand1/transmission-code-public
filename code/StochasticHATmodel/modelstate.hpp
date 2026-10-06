#pragma once
#include "state.hpp"
#include "aggregate.hpp"
#include "paras.hpp"
#include "event_table.hpp"

struct VectorControlState {
    std::vector<VectorControlDeploymentParas> deployments;

    VectorControlState(std::vector<VectorControlDeploymentParas> existing_deployments);

    VectorControlState& addDeployment(VectorControlDeploymentParas const& deployment);
    VectorControlState& operator+= (VectorControlDeploymentParas const& deployment);

    double getTargetDie(const double time, VectorControlParas const& vc_paras) const;
    double getAreaCoverage(const double time) const;
    double getInfectionCoverage(const double time) const;

    private:
    mutable std::vector<VectorControlDeploymentParas>::const_iterator deployment_false_begin = deployments.begin();

};

struct ModelState {
    double time;
    int year;
    State state;
    VectorControlState vc_state;
    CurrentParas paras;
    size_t i_realisation;

    ModelState(const double start_time, State const& state, CurrentParas const& paras, size_t i_realisation);
};

struct ModelAggregates {
    std::vector<std::pair<double,State>> state_table;
    UnsampledCasesTable cases_table;
    SampledCasesTable sampled_cases_table;
    PrevalenceTable prevalence_table;
    EventTable event_table;

    ModelAggregates(const double start_time, const double end_time);
};
