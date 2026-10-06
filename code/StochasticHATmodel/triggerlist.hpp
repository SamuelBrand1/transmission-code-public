#pragma once
#include "triggers.hpp"
#include <vector>
#include <list>


struct TimeTriggerList {
    std::list<std::shared_ptr<TimeTrigger>> triggers {};
    void push_back(std::shared_ptr<TimeTrigger> const& trigger);
    void insert(std::vector<std::shared_ptr<TimeTrigger>>::iterator const& begin, std::vector<std::shared_ptr<TimeTrigger>>::iterator const& end);

    double getNextTime(double currentTime) const;

    std::vector<std::shared_ptr<TimeTrigger>> getTriggers(double currentTime);

    TimeTriggerList& operator+=(TimeTriggerList const& other);
    //TimeTriggerList& operator+=(TimeTriggerList const&& other);

    TimeTriggerList();
    explicit TimeTriggerList(std::vector<std::shared_ptr<TimeTrigger>> const& triggers);
};

struct UnsampledCaseTriggerList {
    std::list<std::shared_ptr<UnsampledCaseTrigger>> triggers {};
    void push_back(std::shared_ptr<UnsampledCaseTrigger> const& trigger);
    void insert(std::vector<std::shared_ptr<UnsampledCaseTrigger>>::iterator const& begin, std::vector<std::shared_ptr<UnsampledCaseTrigger>>::iterator const& end);

    // std::vector<std::shared_ptr<CaseTrigger>>::const_iterator begin() const;
    // std::vector<std::shared_ptr<CaseTrigger>>::const_iterator end() const;

    UnsampledCaseTriggerList& operator+=(UnsampledCaseTriggerList const& other);
    //UnsampledCaseTriggerList& operator+=(UnsampledCaseTriggerList const&& other);

    UnsampledCases executeRecursively(UnsampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream);
    UnsampledCases execute(UnsampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream);

    UnsampledCaseTriggerList();
    explicit UnsampledCaseTriggerList(std::vector<std::shared_ptr<UnsampledCaseTrigger>> const& triggers);
};

struct SampledCaseTriggerList {
    std::list<std::shared_ptr<SampledCaseTrigger>> triggers {};
    void push_back(std::shared_ptr<SampledCaseTrigger> const& trigger);
    void insert(std::vector<std::shared_ptr<SampledCaseTrigger>>::iterator const& begin, std::vector<std::shared_ptr<SampledCaseTrigger>>::iterator const& end);

    // std::vector<std::shared_ptr<CaseTrigger>>::const_iterator begin() const;
    // std::vector<std::shared_ptr<CaseTrigger>>::const_iterator end() const;

    SampledCaseTriggerList& operator+=(SampledCaseTriggerList const& other);
    //UnsampledCaseTriggerList& operator+=(UnsampledCaseTriggerList const&& other);

    UnsampledCases execute(SampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream);

    SampledCaseTriggerList();
    explicit SampledCaseTriggerList(std::vector<std::shared_ptr<SampledCaseTrigger>> const& triggers);
};

// struct TriggerList {
//     TimeTriggerList time_triggers;
//     UnsampledCaseTriggerList case_triggers;

//     TriggerList& operator+=(TimeTriggerList const& other);
//     TriggerList& operator+=(UnsampledCaseTriggerList const& other);
//     TriggerList& operator+=(TriggerList const& other);

//     TriggerList(TimeTriggerList const& time_triggers,UnsampledCaseTriggerList const& case_triggers);

//     template <typename T> T get() const;
// };
