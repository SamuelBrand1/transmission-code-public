#include "event_table.hpp"

Event::Event(
    double time,
    EventType event_type
) :
    time(time),
    event_type(event_type)
{}

VCdeploymentEvent::VCdeploymentEvent(
    double time,
    VectorControlDeploymentParas::VCDeploymentType vc_type,
    double target_die,
    double num_units
) : 
    Event(time,EventType::VC_DEPLOYMENT),
    vc_type(vc_type),
    target_die(target_die),
    num_units(num_units)
{}

ScreenEvent::ScreenEvent(
    double time,
    int num_people_screened,
    ScreeningStrategy strategy
) :
    Event(time,EventType::ACTIVE_SCREEN),
    num_people_screened(num_people_screened),
    strategy(strategy)
{}

RVCEvent::RVCEvent(
    double time,
    RVCEventType type
) :
    Event(time,EventType::REACTIVE_VC),
    rvc_event_type(type)
{}

PSEvent::PSEvent(
    double time,
    PSEventType type
) :
    Event(time,EventType::PASSIVE),
    ps_event_type(type)
{}

InfectionEvent::InfectionEvent(
    double time,
    size_t population_class,
    size_t num_infections
) : 
    Event(time,EventType::INFECTION),
    population_class(population_class),
    num_infections(num_infections)
{}

DeathEvent::DeathEvent(
    double time,
    size_t population_class,
    size_t num_deaths
) : 
    Event(time,EventType::INFECTION),
    population_class(population_class),
    num_deaths(num_deaths)
{}

CaseEvent::CaseEvent(
    double time,
    size_t population_class,
    InfectionStage stage,
    DetectionType type,
    size_t num_cases
) : 
    Event(time,EventType::CASE),
    population_class(population_class),
    stage(stage),
    type(type),
    num_cases(num_cases)
{}

EliminationEvent::EliminationEvent(
    double time,
    Category category
) :
    Event(time,EventType::ELIMINATION_OF_INFECTION),
    category(category)
{}

void EventTable::add(VCdeploymentEvent const& event) {
    vc_events.push_back(std::make_shared<VCdeploymentEvent>(event));
}
void EventTable::add(ScreenEvent const& event) {
    screen_events.push_back(std::make_shared<ScreenEvent>(event));
}
void EventTable::add(RVCEvent const& event) {
    rvc_events.push_back(std::make_shared<RVCEvent>(event));
}
void EventTable::add(PSEvent const& event) {
    ps_events.push_back(std::make_shared<PSEvent>(event));
}
void EventTable::add(InfectionEvent const& event) {
    infection_events.push_back(std::make_shared<InfectionEvent>(event));
}
void EventTable::add(CaseEvent const& event) {
    case_events.push_back(std::make_shared<CaseEvent>(event));
}
void EventTable::add(DeathEvent const& event) {
    death_events.push_back(std::make_shared<DeathEvent>(event));
}
void EventTable::add(EliminationEvent const& event) {
    elimination_events.push_back(std::make_shared<EliminationEvent>(event));
}
