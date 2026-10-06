#include "special_time.hpp"
#include <cmath>
#include <iostream>
#include <algorithm>

bool PeriodicTime::includes(double time) const {
    if (time < start_time) return false;
    if (time >= end_time) return false;
    return fmod(time-start_time,period) == 0;
}
double PeriodicTime::getNextTimeAfter(double time) const {
    if (time < start_time) return start_time;
    if (time >= end_time) return std::numeric_limits<double>::infinity();
    double return_time = time - fmod(time-start_time,period) + period;
    if (return_time >= end_time) return std::numeric_limits<double>::infinity();
    return return_time;
}
std::string PeriodicTime::print() const {
    return std::string("Periodic with period ") + std::to_string(period) + " and start time " + std::to_string(start_time);
}
PeriodicTime::PeriodicTime(double period, double start_time, double end_time) : period(period), start_time(start_time), end_time(end_time) {}

std::unique_ptr<SpecialTime> PeriodicTime::clone() const{
    return std::make_unique<PeriodicTime>(*this);
}

bool Always::includes(double time) const {
    return true;
}
double Always::getNextTimeAfter(double time) const {
    // Always shouldn't cause any stops itself, it should just happen whenever the code stops for some other reason
    return std::numeric_limits<double>::infinity();
}
std::string Always::print() const {
    return "Always";
}
Always::Always(){}

std::unique_ptr<SpecialTime> Always::clone() const{
    return std::make_unique<Always>(*this);
}

bool Never::includes(double time) const {
    return false;
}
double Never::getNextTimeAfter(double time) const {
    return std::numeric_limits<double>::infinity();
}
std::string Never::print() const {
    return "Never";
}
Never::Never(){}

std::unique_ptr<SpecialTime> Never::clone() const{
    return std::make_unique<Never>(*this);
}

bool StartOfYear::includes(double time) const {
    return time == floor(time);
}
double StartOfYear::getNextTimeAfter(double time) const {
    return floor(time) + 1;
}
std::string StartOfYear::print() const {
    return "Start of each year";
}
StartOfYear::StartOfYear(){}

std::unique_ptr<SpecialTime> StartOfYear::clone() const{
    return std::make_unique<StartOfYear>(*this);
}

std::unique_ptr<SpecialTime> SpecialTime::periodic(double period, double start_time, double end_time) {return std::make_unique<PeriodicTime>(period, start_time, end_time);}
std::unique_ptr<SpecialTime> SpecialTime::always() {return std::make_unique<Always>();}
std::unique_ptr<SpecialTime> SpecialTime::never() {return std::make_unique<Never>();}
std::unique_ptr<SpecialTime> SpecialTime::start_of_year() {return std::make_unique<StartOfYear>();}

// #define DEBUG_YEAR_EQUALITY

bool GeneralTime::includes(const double other_time) const {
    if (std::holds_alternative<std::unique_ptr<SpecialTime>>(value)) {
        return std::get<std::unique_ptr<SpecialTime>>(value)->includes(other_time);
    } else if (std::holds_alternative<SpecificTimes>(value)) {
        return std::get<SpecificTimes>(value).includes(other_time);
    } else {
        throw std::string("I shouldn't be here. Unrecognised type in std::variant in GeneralTime::includes");
    }
    // return std::visit([&](auto arg) -> bool {return arg.includes(other_time);},value);
}

std::string GeneralTime::print() const {
    if (std::holds_alternative<std::unique_ptr<SpecialTime>>(value)) {
        return std::get<std::unique_ptr<SpecialTime>>(value)->print();
    } else if (std::holds_alternative<SpecificTimes>(value)) {
        return std::get<SpecificTimes>(value).print();
    } else {
        throw std::string("I shouldn't be here. Unrecognised type in std::variant in GeneralTime::print");
    }
    // return std::visit([&](auto arg) -> std::string {return arg.print();},value);
}

double GeneralTime::getNextTimeAfter(const double time) const {
    if (std::holds_alternative<std::unique_ptr<SpecialTime>>(value)) {
        return std::get<std::unique_ptr<SpecialTime>>(value)->getNextTimeAfter(time);
    } else if (std::holds_alternative<SpecificTimes>(value)) {
        return std::get<SpecificTimes>(value).getNextTimeAfter(time);
    } else {
        throw std::string("I shouldn't be here. Unrecognised type in std::variant in GeneralTime::getNextTimeAfter");
    }
    // return std::visit([&](auto arg) -> bool {return arg.getNextTimeAfter(time);},value);
}

GeneralTime::GeneralTime(std::vector<double> const& time) : value(SpecificTimes(time)) {}
GeneralTime::GeneralTime(double time) : value(SpecificTimes(std::vector<double>{time})) {}
GeneralTime::GeneralTime(SpecificTimes const& time) : value(time) {}
GeneralTime::GeneralTime(std::unique_ptr<SpecialTime> && time) : value(std::move(time)) {}

bool SpecificTimes::includes(const double time) const {
    return std::find(this->begin(),this->end(),time) != this->end();
}
double SpecificTimes::getNextTimeAfter(const double time_now) const {
    double next_time = std::numeric_limits<double>::infinity();
    for (auto target_time : *this) {
        if (target_time < next_time && target_time > time_now) {
            next_time = target_time;
        }
    }
    return next_time;
}
std::string SpecificTimes::print() const {
    std::string times_string = "";
    bool first_time = true;
    for (double time : *this) {
        times_string += std::string(first_time ? "" : ", ") + std::to_string(time);
        first_time = false;
    }
    return times_string;
}

SpecificTimes::SpecificTimes(std::vector<double> const& times) : std::vector<double>(times) {}
