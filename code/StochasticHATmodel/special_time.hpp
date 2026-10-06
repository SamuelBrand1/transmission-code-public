#pragma once
#include <string>
#include <vector>
#include <variant>
#include <memory>
#include <limits>

struct SpecialTime {

    virtual bool includes(const double time) const = 0;
    virtual double getNextTimeAfter(double time) const = 0;
    virtual std::string print() const = 0;
    virtual ~SpecialTime() = default; // Can't be pure virtual, still got to have a superclass destructor as well as derived destructor.

    virtual std::unique_ptr<SpecialTime>  clone() const = 0;

    static std::unique_ptr<SpecialTime> never();
    static std::unique_ptr<SpecialTime> always();
    static std::unique_ptr<SpecialTime> start_of_year();
    static std::unique_ptr<SpecialTime> periodic(double period, double start_time = 0, double end_time = std::numeric_limits<double>::infinity());
};

struct PeriodicTime : SpecialTime {
    double period;
    double start_time;
    double end_time;

    bool includes(const double time) const override;
    double getNextTimeAfter(double time) const override;
    std::string print() const override;
    ~PeriodicTime() override = default;

    std::unique_ptr<SpecialTime>  clone() const override;

    explicit PeriodicTime(double period, double start_time = 0, double end_time = std::numeric_limits<double>::infinity());
};

struct Always : SpecialTime {
    bool includes(const double time) const override;
    double getNextTimeAfter(double time) const override;
    std::string print() const override;
    ~Always() override = default;

    std::unique_ptr<SpecialTime>  clone() const override;

    Always();
};

struct Never : SpecialTime {
    bool includes(const double time) const override;
    double getNextTimeAfter(double time) const override;
    std::string print() const override;
    ~Never() override = default;

    std::unique_ptr<SpecialTime>  clone() const override;

    Never();
};

struct StartOfYear : SpecialTime {
    bool includes(const double time) const override;
    double getNextTimeAfter(double time) const override;
    std::string print() const override;
    ~StartOfYear() override = default;

    std::unique_ptr<SpecialTime>  clone() const override;

    StartOfYear();
};

struct SpecificTimes : std::vector<double> {

    double getNextTimeAfter(const double time) const;
    bool includes(const double time) const;
    std::string print() const;
    SpecificTimes(std::vector<double> const& times);
};

struct GeneralTime {
    std::variant<SpecificTimes,std::unique_ptr<SpecialTime>> value;

    double getNextTimeAfter(const double time) const;
    bool includes(const double other_time) const;

    std::string print() const;

    GeneralTime(double time = std::numeric_limits<double>::infinity());
    GeneralTime(SpecificTimes const& time);
    GeneralTime(std::vector<double> const& time);
    GeneralTime(std::unique_ptr<SpecialTime> && time);
};

//bool operator==(const double time, const GeneralTime& general_time);
