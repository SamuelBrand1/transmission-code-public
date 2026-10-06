#include "modelstate.hpp"

ModelState::ModelState(
    const double start_time,
    State const& state,
    CurrentParas const& paras,
    size_t i_realisation
) :
    time(start_time),
    year(static_cast<int>(floor(start_time))),
    state(state),
    vc_state(paras.vector.historical_VC),
    paras(paras),
    i_realisation(i_realisation)
{}

ModelAggregates::ModelAggregates(
    const double start_time,
    const double end_time
) :
    state_table(),
    cases_table(static_cast<int>(floor(start_time)), static_cast<int>(ceil(end_time)-1)),
    sampled_cases_table(static_cast<int>(floor(start_time)), static_cast<int>(ceil(end_time)-1)),
    prevalence_table(static_cast<int>(floor(start_time)), static_cast<int>(ceil(end_time)-1)),
    event_table()
{}

VectorControlState::VectorControlState(std::vector<VectorControlDeploymentParas> existing_deployments) : deployments(existing_deployments) {}

double VectorControlState::getTargetDie(const double time, VectorControlParas const& vc_paras) const {
    if (deployment_false_begin == deployments.end()) return 0;

    // Temporarily while we're only looking at the last deployment
    deployment_false_begin = deployments.end() - 1;
    VectorControlDeploymentParas const last_deployment = *deployment_false_begin;

    return last_deployment.getTargetDie(time, vc_paras);
}

double VectorControlState::getAreaCoverage(const double time) const {
    if (deployment_false_begin == deployments.end()) return 0;

    // Temporarily while we're only looking at the last deployment
    deployment_false_begin = deployments.end() - 1;
    VectorControlDeploymentParas const last_deployment = *deployment_false_begin;

    return last_deployment.area_coverage;
}

double VectorControlState::getInfectionCoverage(const double time) const {
    if (deployment_false_begin == deployments.end()) return 0;

    // Temporarily while we're only looking at the last deployment
    deployment_false_begin = deployments.end() - 1;
    VectorControlDeploymentParas const last_deployment = *deployment_false_begin;

    return last_deployment.infection_coverage;
}


VectorControlState& VectorControlState::addDeployment(VectorControlDeploymentParas const& deployment) {
    deployments.push_back(deployment);
    return *this;
}
VectorControlState& VectorControlState::operator+= (VectorControlDeploymentParas const& deployment) {
    return this->addDeployment(deployment);
}
