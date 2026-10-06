#include "aggregate.hpp"
#include <math.h>
#include <string>
#include <iostream>
#include <assert.h>

UnsampledCases::UnsampledCases(
    const int year,
    const int ActiveS,
    const int Active1,
    const int Active2,
    const int ActiveFP,
    const int ActiveTTS,
    const int ActiveTT1,
    const int ActiveTT2,
    const int ActiveTTFP,
    const int Passive1,
    const int Passive2,
    const int Deaths,
    const int NewInfH,
    const int NewInfA,
    const int NumScreened
) :
    year(year),
    ActiveS(ActiveS),
    Active1(Active1),
    Active2(Active2),
    ActiveFP(ActiveFP),
    ActiveTTS(ActiveTTS),
    ActiveTT1(ActiveTT1),
    ActiveTT2(ActiveTT2),
    ActiveTTFP(ActiveTTFP),
    Passive1(Passive1),
    Passive2(Passive2),
    Deaths(Deaths),
    NewInfH(NewInfH),
    NewInfA(NewInfA),
    NumScreened(NumScreened)
{}

UnsampledCases UnsampledCases::operator+(UnsampledCases const& other) const& {
    int result_year;
    if (this->year == other.year) {
        result_year = this->year;
    } else {
        throw std::string("Adding UnsampledCases objects from different years (+)");
    };
    return UnsampledCases(
        result_year,
        this->ActiveS+other.ActiveS,
        this->Active1+other.Active1,
        this->Active2+other.Active2,
        this->ActiveFP+other.ActiveFP,
        this->ActiveTTS+other.ActiveTTS,
        this->ActiveTT1+other.ActiveTT1,
        this->ActiveTT2+other.ActiveTT2,
        this->ActiveTTFP+other.ActiveTTFP,
        this->Passive1+other.Passive1,
        this->Passive2+other.Passive2,
        this->Deaths+other.Deaths,
        this->NewInfH+other.NewInfH,
        this->NewInfA+other.NewInfA,
        this->NumScreened+other.NumScreened
    );
}

UnsampledCases& UnsampledCases::operator+=(UnsampledCases const& other) {
    if (this->year == other.year) {
        this->ActiveS    += other.ActiveS;
        this->Active1    += other.Active1;
        this->Active2    += other.Active2;
        this->ActiveFP   += other.ActiveFP;
        this->ActiveTTS  += other.ActiveTTS;
        this->ActiveTT1  += other.ActiveTT1;
        this->ActiveTT2  += other.ActiveTT2;
        this->ActiveTTFP += other.ActiveTTFP;
        this->Passive1   += other.Passive1;
        this->Passive2   += other.Passive2;
        this->Deaths     += other.Deaths;
        this->NewInfH    += other.NewInfH;
        this->NewInfA    += other.NewInfA;
        this->NumScreened+= other.NumScreened;
    } else {
        throw std::string("Adding UnsampledCases objects from different years (+=)");
    }
    return *this;
}

bool UnsampledCases::isEmpty() const {
    return total_cases(true, true) + Deaths + NewInfH + NewInfA == 0;
}

UnsampledCases::operator bool() const {
    return !isEmpty();
}

int UnsampledCases::total_cases(bool count_false_positive, bool count_unconfirmed_rdt) const {
    return total_active_cases(count_unconfirmed_rdt, count_false_positive) + total_passive_cases();
}

int UnsampledCases::total_passive_cases() const {
    return Passive1+Passive2;
}

int UnsampledCases::total_active_cases(bool count_false_positive, bool count_unconfirmed_rdt) const {
    return ActiveS+Active1+Active2 + count_unconfirmed_rdt*(ActiveTTS+ActiveTT1+ActiveTT2) + count_false_positive*ActiveFP + count_false_positive*count_unconfirmed_rdt*ActiveTTFP;
}

int UnsampledCases::total_active_cases_confirmed() const {
    return total_active_cases(false);
}

int UnsampledCases::total_active_cases_rdt() const {
    return total_active_cases(true);
}



SampledCases::SampledCases(
    const int year,
    const int ActiveS,
    const int Active1,
    const int Active2,
    const int ActiveSFP,
    const int Active1FP,
    const int Active2FP,
    const int ActiveTTS,
    const int ActiveTT1,
    const int ActiveTT2,
    const int ActiveTTSFP,
    const int ActiveTT1FP,
    const int ActiveTT2FP,
    const int Passive1,
    const int Passive2,
    const int Deaths
) :
    year(year),
    ActiveS(ActiveS),
    Active1(Active1),
    Active2(Active2),
    ActiveSFP(ActiveSFP),
    Active1FP(Active1FP),
    Active2FP(Active2FP),
    ActiveTTS(ActiveTTS),
    ActiveTT1(ActiveTT1),
    ActiveTT2(ActiveTT2),
    ActiveTTSFP(ActiveTTSFP),
    ActiveTT1FP(ActiveTT1FP),
    ActiveTT2FP(ActiveTT2FP),
    Passive1(Passive1),
    Passive2(Passive2),
    Deaths(Deaths),
    ActiveFP(ActiveSFP+Active1FP+Active2FP),
    ActiveTTFP(ActiveTTSFP+ActiveTT1FP+ActiveTT2FP)
{}

bool SampledCases::isEmpty() const {
    // if (!Deaths.has_value()) throw "(SampledCases) Deaths unitialised";s
    return total_cases(true, true) + Deaths == 0;
}

SampledCases::operator bool() const {
    return !isEmpty();
}

int SampledCases::total_cases(bool count_false_positive, bool count_unconfirmed_rdt) const {
    return total_active_cases(count_unconfirmed_rdt, count_false_positive) + total_passive_cases();
}

int SampledCases::total_passive_cases() const {
    return Passive1+Passive2;
}

int SampledCases::total_active_cases(bool count_false_positive, bool count_unconfirmed_rdt) const {
    return ActiveS+Active1+Active2 + count_unconfirmed_rdt*(ActiveTTS+ActiveTT1+ActiveTT2) + count_false_positive*(ActiveSFP+Active1FP+Active2FP) + count_false_positive*count_unconfirmed_rdt*(ActiveTTSFP+ActiveTT1FP+ActiveTT2FP);
}

int SampledCases::total_active_cases_confirmed() const {
    return total_active_cases(false);
}

int SampledCases::total_active_cases_rdt() const {
    return total_active_cases(true);
}


template<class Cases>
int CaseDef<Cases>::count_cases(Cases cases) const {

    // Multiply by the bool switches to filter the cases

    return
    cases.Active1  * (active_detection * lab_confirmed * stage_1) +
    cases.Active2  * (active_detection * lab_confirmed * stage_2) +
    cases.ActiveS  * (active_detection * lab_confirmed * asymptomatic) +
    cases.ActiveFP * (active_detection * lab_confirmed * false_positives) +
    // Remove the confirmed cases from the TT leaving only the unconfirmed cases
    (cases.ActiveTT1  - cases.Active1)  * (active_detection * rdt_positive_lab_negative * stage_1) +
    (cases.ActiveTT2  - cases.Active2)  * (active_detection * rdt_positive_lab_negative * stage_2) +
    (cases.ActiveTTS  - cases.ActiveS)  * (active_detection * rdt_positive_lab_negative * asymptomatic) +
    (cases.ActiveTTFP - cases.ActiveFP) * (active_detection * rdt_positive_lab_negative * false_positives) +

    cases.Passive1 * (passive_detection * stage_1) +
    cases.Passive2 * (passive_detection * stage_2);
}

template<class Cases>
CaseDef<Cases>::CaseDef(
    bool active_detection, bool passive_detection,
    bool asymptomatic, bool stage_1, bool stage_2, bool false_positives,
    bool lab_confirmed, bool rdt_positive_lab_negative
) :
    active_detection(active_detection), passive_detection(passive_detection),
    asymptomatic(asymptomatic), stage_1(stage_1), stage_2(stage_2), false_positives(false_positives),
    lab_confirmed(lab_confirmed), rdt_positive_lab_negative(rdt_positive_lab_negative)
{}

template<class Cases>
std::string CaseDef<Cases>::print() const {
    std::string detection_type_string = "";
    if (active_detection && passive_detection) {
        detection_type_string = "all";
    } else if (active_detection && !passive_detection) {
        detection_type_string = "active";
    } else if (passive_detection && !active_detection) {
        detection_type_string = "passive";
    } else if (!passive_detection && !active_detection) {
        return "impossible (neither active nor passive)";
    };

    std::string stage_string = "";
    bool first_stage_part = true;
    if (asymptomatic) {
        stage_string += " asymptomatic";
        first_stage_part = false;
    };
    if (stage_1) {
        stage_string += std::string(first_stage_part ? "" : " or") + " stage 1";
        first_stage_part = false;
    };
    if (stage_2) {
        stage_string += std::string(first_stage_part ? "" : " or") + " stage 2";
        first_stage_part = false;
    };
    if (false_positives) {
        stage_string += std::string(first_stage_part ? "" : " or") + " false positive";
        first_stage_part = false;
    };
    if (first_stage_part) {
        return "impossible (no disease stage)";
    };

    std::string confirmation_string = "";
    if (active_detection) {
        if (lab_confirmed && rdt_positive_lab_negative) {
            confirmation_string = " lab-confirmed or unconfirmed RDT";
        } else if (lab_confirmed && !rdt_positive_lab_negative) {
            confirmation_string = " lab-confirmed";
        } else if (!lab_confirmed && rdt_positive_lab_negative) {
            confirmation_string = " unconfirmed RDT";
        } else if (!passive_detection && !active_detection) {
            return "impossible (no detection stage)";
        };
    }

    return detection_type_string + stage_string + confirmation_string;
}

// We will never be making decisions based on RDTs, with the current parameterisation
bool default_count_unconfirmed = false;

template<class Cases>
CaseDef<Cases> CaseDef<Cases>::active_confirmed(bool asymptomatic, bool stage_1, bool stage_2, bool falsepos) {
    return CaseDef<Cases>(
        true,false,
        asymptomatic,stage_1,stage_2,falsepos,
        true,default_count_unconfirmed
    );
}

template<class Cases>
CaseDef<Cases> CaseDef<Cases>::passive_confirmed(bool stage_1, bool stage_2) {
    bool asymptomatic = false; // No asymp passive cases
    bool falsepos = false; // No falsepos passive cases

    return CaseDef<Cases>(
        false,true,
        asymptomatic,stage_1,stage_2,falsepos,
        true,default_count_unconfirmed
    );
}

template<class Cases>
CaseDef<Cases> CaseDef<Cases>::all_confirmed(bool asymptomatic, bool stage_1, bool stage_2, bool falsepos) {
    return CaseDef<Cases>(
        true,true,
        asymptomatic,stage_1,stage_2,falsepos,
        true,default_count_unconfirmed
    );
}

template<class Cases>
CaseDef<Cases> CaseDef<Cases>::none() {
    return CaseDef<Cases>(
        false,false,
        false,false,false,false,
        false,false
    );
}

template struct CaseDef<UnsampledCases>;
template struct CaseDef<SampledCases>;

Prevalence::Prevalence(
    const int    year,
    const double start_t,
    const double end_t,
    const double Infection,
    const double PersonYrs1,
    const double PersonYrs2,
    const double PersonYrsS,
    const double AnimalYrs,
    const bool   Transmission,
    const double PerfectSpec,
    const double MeanPrevPctH,
    const double MeanPrevPctS,
    const double MeanPrevPctA,
    const double MeanPrevPctV,
    const double MeanPrevPctVsal
) :
    year(year),
    start_t(start_t),
    end_t(end_t),
    Infection(Infection),
    PersonYrs1(PersonYrs1),
    PersonYrs2(PersonYrs2),
    PersonYrsS(PersonYrsS),
    AnimalYrs(AnimalYrs),
    Transmission(Transmission),
    PerfectSpec(PerfectSpec),
    MeanPrevPctH(MeanPrevPctH),
    MeanPrevPctS(MeanPrevPctS),
    MeanPrevPctA(MeanPrevPctA),
    MeanPrevPctV(MeanPrevPctV),
    MeanPrevPctVsal(MeanPrevPctVsal)
{
    assert(year < std::numeric_limits<int>::max() - 1 && "Year value overflow");
    if (year != floor(start_t) || end_t > year + 1) {
        throw std::string("Year issue in PrevalenceTable");
    }
}

Prevalence& Prevalence::operator+=(Prevalence const& other) {

    if (this->end_t != other.start_t) {
        throw std::string("Non-adjacent prevalences");
    }
    double total_duration = this->duration() + other.duration();
    double weight = this->duration()/total_duration;
    double other_weight = 1 - weight;

    this->Transmission |= other.Transmission;

    this->PersonYrsS += other.PersonYrsS;
    this->PersonYrs1 += other.PersonYrs1;
    this->PersonYrs2 += other.PersonYrs2;
    this->AnimalYrs  += other.AnimalYrs;
    this->Infection    = weight*this->Infection    + other_weight*other.Infection;
    this->PerfectSpec  = weight*this->PerfectSpec  + other_weight*other.PerfectSpec;
    this->MeanPrevPctH = weight*this->MeanPrevPctH + other_weight*other.MeanPrevPctH;
    this->MeanPrevPctS = weight*this->MeanPrevPctS + other_weight*other.MeanPrevPctS;
    this->MeanPrevPctA = weight*this->MeanPrevPctA + other_weight*other.MeanPrevPctA;
    this->MeanPrevPctV = weight*this->MeanPrevPctV + other_weight*other.MeanPrevPctV;
    this->MeanPrevPctVsal = weight*this->MeanPrevPctVsal + other_weight*other.MeanPrevPctVsal;
    this->end_t = other.end_t;
    return *this;
}

double Prevalence::duration() const {
    return end_t - start_t;
}

Prevalence Prevalence::operator+(Prevalence const& other) {
    try
    {
        Prevalence result (*this);
        result += other;
        return result;
    }
    catch(...)
    {
        Prevalence result (other);
        result += *this;
        return result;
    }

}


UnsampledCasesTable::UnsampledCasesTable(const int minYear,const int maxYear) :
    minYear(minYear), maxYear(maxYear)
{
    // if (maxYear < minYear) {
    //     throw std::string("maxYear < minYear in UnsampledCasesTable::UnsampledCasesTable(const int minYear, const int maxYear)");
    // }
    for (int year = minYear; year <= maxYear; ++year) {
        cases[year] = UnsampledCases(year);
    }
}

UnsampledCases& UnsampledCasesTable::operator[](int year){
    return cases[year];
}
const UnsampledCases UnsampledCasesTable::operator[](int year) const {
    try {
        return cases.at(year); // Necessary because cases::operator[] is not const because it inserts a new element if none exists
    } catch(...) {
        #ifdef DEBUG_PRINT
            std::cout << "Tried to get a year out of range (" << std::to_string(year) << ")\n";
        #endif
        return UnsampledCases();
    }
}

int UnsampledCasesTable::size() const {
    return maxYear - minYear + 1;
}


SampledCasesTable::SampledCasesTable(const int minYear,const int maxYear) :
    minYear(minYear), maxYear(maxYear)
{
    // if (maxYear < minYear) {
    //     throw std::string("maxYear < minYear in UnsampledCasesTable::UnsampledCasesTable(const int minYear, const int maxYear)");
    // }
    for (int year = minYear; year <= maxYear; ++year) {
        cases[year] = SampledCases(year);
    }
}

SampledCases& SampledCasesTable::operator[](int year){
    return cases[year];
}
const SampledCases SampledCasesTable::operator[](int year) const {
    try {
        return cases.at(year); // Necessary because cases::operator[] is not const because it inserts a new element if none exists
    } catch(...) {
        #ifdef DEBUG_PRINT
            std::cout << "Tried to get a year out of range (" << std::to_string(year) << ")\n";
        #endif
        return SampledCases();
    }
}

int SampledCasesTable::size() const {
    return maxYear - minYear + 1;
}


PrevalenceTable::PrevalenceTable(const int minYear,const int maxYear) :
    minYear(minYear), maxYear(maxYear)
{
    // if (maxYear < minYear) {
    //     throw std::string("maxYear < minYear in UnsampledCasesTable::UnsampledCasesTable(const int minYear, const int maxYear)");
    // }
    for (int year = minYear; year <= maxYear; ++year) {
        prevalences[year] = Prevalence(year,static_cast<double>(year),static_cast<double>(year));
    }
}

Prevalence& PrevalenceTable::operator[](int year){
    return prevalences[year];
}
const Prevalence PrevalenceTable::operator[](int year) const {
    try {
        return prevalences.at(year); // Necessary because cases::operator[] is not const because it inserts a new element if none exists
    } catch(...) {
        #ifdef DEBUG_PRINT
            std::cout << "Tried to get a year out of range (" << std::to_string(year) << ")\n";
        #endif
        constexpr double nan = std::numeric_limits<double>::quiet_NaN();
        return Prevalence(year,year,year,false,nan,nan,nan,1,0,nan,nan,nan,nan,nan);
    }
}
int PrevalenceTable::size() const {
    return maxYear - minYear + 1;
}
