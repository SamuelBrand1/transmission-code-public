#include "triggerlist.hpp"
#include <algorithm>
#include <iterator>

void TimeTriggerList::push_back(std::shared_ptr<TimeTrigger> const& trigger) {
    triggers.push_back(trigger);
    this->triggers.sort([](std::shared_ptr<TimeTrigger> const& a,std::shared_ptr<TimeTrigger> const& b){return (a->priority < b->priority);});
}
void TimeTriggerList::insert(std::vector<std::shared_ptr<TimeTrigger>>::iterator const& begin, std::vector<std::shared_ptr<TimeTrigger>>::iterator const& end) {
    triggers.insert(triggers.end(),begin,end);
    this->triggers.sort([](std::shared_ptr<TimeTrigger> const& a,std::shared_ptr<TimeTrigger> const& b){return (a->priority < b->priority);});
}
double TimeTriggerList::getNextTime(double currentTime) const {
    double nextTime = std::numeric_limits<double>::infinity();
    for (auto it = triggers.begin(); it != triggers.end(); ++it) {
        GeneralTime const& t = (*it)->times;
        if (t.getNextTimeAfter(currentTime) < nextTime) {
            nextTime = t.getNextTimeAfter(currentTime);
        }
    }
    return nextTime;
}

std::vector<std::shared_ptr<TimeTrigger>> TimeTriggerList::getTriggers(double currentTime) {
    this->triggers.sort([](std::shared_ptr<TimeTrigger> const& a,std::shared_ptr<TimeTrigger> const& b){return (a->priority < b->priority);});
    std::vector<std::shared_ptr<TimeTrigger>> filtered_triggers {};
    std::copy_if(triggers.begin(),triggers.end(),std::back_inserter(filtered_triggers),[&](std::shared_ptr<TimeTrigger> t){
        return t->times.includes(currentTime);
    });
    return filtered_triggers;
}

TimeTriggerList::TimeTriggerList() {}

TimeTriggerList::TimeTriggerList(std::vector<std::shared_ptr<TimeTrigger>> const& triggers) : triggers(triggers.begin(),triggers.end()) {
    this->triggers.sort([](std::shared_ptr<TimeTrigger> const& a,std::shared_ptr<TimeTrigger> const& b){return (a->priority < b->priority);});
}

TimeTriggerList& TimeTriggerList::operator+=(TimeTriggerList const& other) {
    triggers.insert(triggers.end(),other.triggers.begin(),other.triggers.end());
    return *this;
}

void UnsampledCaseTriggerList::push_back(std::shared_ptr<UnsampledCaseTrigger> const& trigger) {
    triggers.push_back(trigger);
    this->triggers.sort([](std::shared_ptr<UnsampledCaseTrigger> const& a,std::shared_ptr<UnsampledCaseTrigger> const& b){return (a->priority < b->priority);});
}
void UnsampledCaseTriggerList::insert(std::vector<std::shared_ptr<UnsampledCaseTrigger>>::iterator const& begin, std::vector<std::shared_ptr<UnsampledCaseTrigger>>::iterator const& end) {
    triggers.insert(triggers.end(),begin,end);
    this->triggers.sort([](std::shared_ptr<UnsampledCaseTrigger> const& a,std::shared_ptr<UnsampledCaseTrigger> const& b){return (a->priority < b->priority);});
}

UnsampledCaseTriggerList::UnsampledCaseTriggerList() {}

UnsampledCaseTriggerList::UnsampledCaseTriggerList(std::vector<std::shared_ptr<UnsampledCaseTrigger>> const& triggers) : triggers(triggers.begin(),triggers.end()) {
    this->triggers.sort([](std::shared_ptr<UnsampledCaseTrigger> const& a,std::shared_ptr<UnsampledCaseTrigger> const& b){return (a->priority < b->priority);});
}


UnsampledCases UnsampledCaseTriggerList::executeRecursively(UnsampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream) {

    UnsampledCases new_cases(cases.year);
    UnsampledCases untriggered_cases = cases;

    bool more_triggers_needed = true;
    while (more_triggers_needed) {
        UnsampledCases this_round_cases = this->execute(untriggered_cases, state, aggregates, out_stream);

        new_cases += this_round_cases;

        untriggered_cases = this_round_cases;
        more_triggers_needed = untriggered_cases.total_active_cases(true) > 0;
    }
    return new_cases;
}

UnsampledCases UnsampledCaseTriggerList::execute(UnsampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream) {

    this->triggers.sort([](std::shared_ptr<UnsampledCaseTrigger> const& a,std::shared_ptr<UnsampledCaseTrigger> const& b){return (a->priority < b->priority);});

    UnsampledCases new_cases(cases.year);
    for (std::shared_ptr<UnsampledCaseTrigger> trigger : triggers) {
        UnsampledCases this_trigger_cases = trigger->execute(cases, state, aggregates, out_stream);
        new_cases += this_trigger_cases;
    }
    return new_cases;
}

UnsampledCaseTriggerList& UnsampledCaseTriggerList::operator+=(UnsampledCaseTriggerList const& other) {
    triggers.insert(triggers.end(),other.triggers.begin(),other.triggers.end());
    return *this;
}

void SampledCaseTriggerList::push_back(std::shared_ptr<SampledCaseTrigger> const& trigger) {
    triggers.push_back(trigger);
    this->triggers.sort([](std::shared_ptr<SampledCaseTrigger> const& a,std::shared_ptr<SampledCaseTrigger> const& b){return (a->priority < b->priority);});
}
void SampledCaseTriggerList::insert(std::vector<std::shared_ptr<SampledCaseTrigger>>::iterator const& begin, std::vector<std::shared_ptr<SampledCaseTrigger>>::iterator const& end) {
    triggers.insert(triggers.end(),begin,end);
    this->triggers.sort([](std::shared_ptr<SampledCaseTrigger> const& a,std::shared_ptr<SampledCaseTrigger> const& b){return (a->priority < b->priority);});
}

SampledCaseTriggerList::SampledCaseTriggerList() {}

SampledCaseTriggerList::SampledCaseTriggerList(std::vector<std::shared_ptr<SampledCaseTrigger>> const& triggers) : triggers(triggers.begin(),triggers.end()) {
    this->triggers.sort([](std::shared_ptr<SampledCaseTrigger> const& a,std::shared_ptr<SampledCaseTrigger> const& b){return (a->priority < b->priority);});
}

UnsampledCases SampledCaseTriggerList::execute(SampledCases const& cases, ModelState& state, ModelAggregates& aggregates, std::ostream& out_stream) {

    this->triggers.sort([](std::shared_ptr<SampledCaseTrigger> const& a,std::shared_ptr<SampledCaseTrigger> const& b){return (a->priority < b->priority);});

    UnsampledCases new_cases(cases.year);
    for (std::shared_ptr<SampledCaseTrigger> trigger : triggers) {
        UnsampledCases this_trigger_cases = trigger->execute(cases, state, aggregates, out_stream);
        new_cases += this_trigger_cases;
    }
    return new_cases;
}

SampledCaseTriggerList& SampledCaseTriggerList::operator+=(SampledCaseTriggerList const& other) {
    triggers.insert(triggers.end(),other.triggers.begin(),other.triggers.end());
    return *this;
}
