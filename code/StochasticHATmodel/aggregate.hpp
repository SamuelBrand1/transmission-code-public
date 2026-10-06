#pragma once
#include <map>
#include <optional>
#include "paras.hpp"

struct SampledCases {
    int year;

    int ActiveS;
    int Active1;
    int Active2;
    int ActiveSFP;
    int Active1FP;
    int Active2FP;
    int ActiveTTS;
    int ActiveTT1;
    int ActiveTT2;
    int ActiveTTSFP;
    int ActiveTT1FP;
    int ActiveTT2FP;
    int Passive1;
    int Passive2;
    int Deaths;

    int ActiveFP; // For compatibility
    int ActiveTTFP;

    // SampledCases operator+(SampledCases const& other) const&;
    // SampledCases& operator+=(SampledCases const& other);

    bool isEmpty() const;
    operator bool() const;
    int total_cases(bool count_false_positive = true, bool count_unconfirmed_rdt = false) const;
    int total_passive_cases() const;
    int total_active_cases(bool count_false_positive = true, bool count_unconfirmed_rdt = false) const;
    int total_active_cases_confirmed() const;
    int total_active_cases_rdt() const;
// private:
    explicit SampledCases(
        const int year       = -1,
        const int ActiveS    = 0,
        const int Active1    = 0,
        const int Active2    = 0,
        const int ActiveSFP   = 0,
        const int Active1FP = 0,
        const int Active2FP = 0,
        const int ActiveTTS  = 0,
        const int ActiveTT1  = 0,
        const int ActiveTT2  = 0,
        const int ActiveTTSFP = 0,
        const int ActiveTT1FP = 0,
        const int ActiveTT2FP = 0,
        const int Passive1   = 0,
        const int Passive2   = 0,
        const int Deaths     = 0
    );
};

struct UnsampledCases {
    int year;

    int ActiveS;
    int Active1;
    int Active2;
    int ActiveFP;
    int ActiveTTS;
    int ActiveTT1;
    int ActiveTT2;
    int ActiveTTFP;
    int Passive1;
    int Passive2;
    int Deaths;
    int NewInfH;
    int NewInfA;
    int NumScreened;

    explicit UnsampledCases(
        const int year       = -1,
        const int ActiveS    = 0,
        const int Active1    = 0,
        const int Active2    = 0,
        const int ActiveFP   = 0,
        const int ActiveTTS  = 0,
        const int ActiveTT1  = 0,
        const int ActiveTT2  = 0,
        const int ActiveTTFP = 0,
        const int Passive1   = 0,
        const int Passive2   = 0,
        const int Deaths     = 0,
        const int NewInfH    = 0,
        const int NewInfA    = 0,
        const int NumScreened= 0
    );

    UnsampledCases operator+(UnsampledCases const& other) const&;
    UnsampledCases& operator+=(UnsampledCases const& other);

    bool isEmpty() const;
    operator bool() const;
    int total_cases(bool count_false_positive = true, bool count_unconfirmed_rdt = false) const;
    int total_passive_cases() const;
    int total_active_cases(bool count_false_positive = true, bool count_unconfirmed_rdt = false) const;
    int total_active_cases_confirmed() const;
    int total_active_cases_rdt() const;

    SampledCases sample(CurrentParas const& paras, unsigned long const& hash_val) const; // defined in sampling.cpp
};

template <class Cases>
struct CaseDef {

    // Method of detection
    bool active_detection;
    bool passive_detection;

    // Underlying epi state
    bool asymptomatic; // Active only
    bool stage_1;
    bool stage_2;
    bool false_positives; // Active only

    // Diagnostic certainty (active only)
    bool lab_confirmed;
    bool rdt_positive_lab_negative;

    int count_cases(Cases cases) const;

    CaseDef(
        bool active_detection, bool passive_detection,
        bool asymptomatic, bool stage_1, bool stage_2, bool false_positives,
        bool lab_confirmed, bool rdt_positive_lab_negative
    );

    std::string print() const;

    static CaseDef active_confirmed(bool asymptomatic, bool stage_1, bool stage_2, bool falsepos);
    static CaseDef passive_confirmed(bool stage_1, bool stage_2);
    static CaseDef all_confirmed(bool asymptomatic, bool stage_1, bool stage_2, bool falsepos);
    static CaseDef none();
};
using UnsampledCaseDef = CaseDef<UnsampledCases>;
using SampledCaseDef = CaseDef<SampledCases>;

struct Prevalence {
    int year;

    double start_t;
    double end_t;
    double duration() const;

    double Infection;

    double PersonYrs1;
    double PersonYrs2;
    double PersonYrsS;
    double AnimalYrs;

    bool Transmission;
    double PerfectSpec;

    double MeanPrevPctH;
    double MeanPrevPctS;
    double MeanPrevPctA;
    double MeanPrevPctV;
    double MeanPrevPctVsal;

    explicit Prevalence(
        const int    year            = -1,
        const double start_t         = -1,
        const double end_t           = -1,
        const double Infection       = 0,
        const double PersonYrs1      = 0,
        const double PersonYrs2      = 0,
        const double PersonYrsS      = 0,
        const double AnimalYrs       = 0,
        const bool   Transmission    = false,
        const double PerfectSpec     = 0,
        const double MeanPrevPctH    = 0,
        const double MeanPrevPctS    = 0,
        const double MeanPrevPctA    = 0,
        const double MeanPrevPctV    = 0,
        const double MeanPrevPctVsal = 0
    );

    Prevalence& operator+=(Prevalence const& other);
    Prevalence operator+(Prevalence const& other);
};


struct UnsampledCasesTable {
    int minYear;
    int maxYear;
    std::map<int,UnsampledCases> cases;

    UnsampledCasesTable(const int minYear,const int maxYear);

    UnsampledCases& operator[](int year);
    const UnsampledCases operator[](int year) const;

    int size() const;
};


struct SampledCasesTable {
    int minYear;
    int maxYear;
    std::map<int,SampledCases> cases;

    SampledCasesTable(const int minYear,const int maxYear);

    SampledCases& operator[](int year);
    const SampledCases operator[](int year) const;

    int size() const;
};

struct PrevalenceTable {
    int minYear;
    int maxYear;
    std::map<int,Prevalence> prevalences;

    PrevalenceTable(const int minYear,const int maxYear);

    Prevalence& operator[](int year);
    const Prevalence operator[](int year) const;

    int size() const;
};
