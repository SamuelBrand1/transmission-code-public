#pragma once
#include <vector>
#include <memory>
#include <limits>
#include "paras.hpp"

// The entire implementation of this class is a bit dirty. It would be nice to not have the EventTable class be a bunch of separate vectors and have some actual polymorphism but that's not the priority right now.

struct Event {
    double time;
    enum class EventType {
        VC_DEPLOYMENT,
        ACTIVE_SCREEN,
        REACTIVE_VC,
        PASSIVE,
        INFECTION,
        CASE,
        ELIMINATION_OF_INFECTION
    } event_type;
protected:
    Event(double time, EventType event_type);
};

struct VCdeploymentEvent : Event {
    VectorControlDeploymentParas::VCDeploymentType vc_type;
    double target_die;
    double num_units;

    VCdeploymentEvent(double time, VectorControlDeploymentParas::VCDeploymentType vc_type, double target_die, double num_units);
};

struct RVCEvent : Event {
    enum class RVCEventType {
        RVC_NEW,
        RVC_EXTEND
    } rvc_event_type;
    explicit RVCEvent(double time, RVCEventType type = RVCEventType::RVC_NEW);
};

struct ScreenEvent : Event {
    int num_people_screened;
    ScreeningStrategy strategy;

    ScreenEvent(double time, int num_people_screened, ScreeningStrategy strategy);
};

struct PSEvent : Event {
    enum class PSEventType {
        PS_SCALEBACK
    } ps_event_type;

    PSEvent(double time, PSEventType type);
};

struct InfectionEvent : Event {
    size_t population_class;
    size_t num_infections;

    InfectionEvent(double time, size_t population_class, size_t num_infections);
};

struct DeathEvent : Event {
    size_t population_class;
    size_t num_deaths;

    DeathEvent(double time, size_t population_class, size_t num_deaths);
};

struct CaseEvent : Event {
    size_t population_class;
    enum class InfectionStage {
        UNINFECTED,
        STAGE_S,
        STAGE_1,
        STAGE_2
    } stage;
    enum class DetectionType {
        PASSIVE,
        ACTIVE_UNCONFIRMED,
        ACTIVE_CONFIRMED
    } type;
    size_t num_cases;

    CaseEvent(double time, size_t population_class, InfectionStage stage, DetectionType type, size_t num_cases);
};

struct EliminationEvent : Event {
    enum class Category {
        HUMAN,
        ANIMAL,
        BOTH
    } category;
    EliminationEvent(double time, Category category);
};

struct EventTable {
    std::vector<std::shared_ptr<VCdeploymentEvent>> vc_events;
    std::vector<std::shared_ptr<ScreenEvent>> screen_events;
    std::vector<std::shared_ptr<RVCEvent>> rvc_events;
    std::vector<std::shared_ptr<PSEvent>> ps_events;
    std::vector<std::shared_ptr<InfectionEvent>> infection_events;
    std::vector<std::shared_ptr<CaseEvent>> case_events;
    std::vector<std::shared_ptr<DeathEvent>> death_events;
    std::vector<std::shared_ptr<EliminationEvent>> elimination_events;

    void add(VCdeploymentEvent const& event);
    void add(ScreenEvent const& event);
    void add(RVCEvent const& event);
    void add(PSEvent const& event);
    void add(InfectionEvent const& event);
    void add(CaseEvent const& event);
    void add(DeathEvent const& event);
    void add(EliminationEvent const& event);
};
