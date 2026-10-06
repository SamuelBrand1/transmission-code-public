#pragma once
#include <vector>
#include <string>

// struct YearList {
//     std::vector<int> get_vals(int current_year) const;

//     static YearList relative(std::vector<int> const& relative_years);
//     static YearList relative(int relative_year);
//     static YearList relative();
//     static YearList absolute(std::vector<int> const& years);
//     static YearList absolute(int year);
//     static YearList absolute();

//     static YearList last_year();
//     static YearList last_n_years(int num_years);

//     YearList& append(int year);
//     YearList& append(std::vector<int> const& year);
//     YearList& append_range(int start, int num_years);
//     YearList& append_range_reverse(int start, int num_years);

//     std::string print() const;

//     private:
//     std::vector<int> years;
//     bool is_relative;
//     explicit YearList(std::vector<int> years, bool relative);
//     explicit YearList(int year, bool relative);
//     explicit YearList(bool relative);
// };

template <typename TimeType>
struct GenericTimeList {
    std::vector<TimeType> get_vals(TimeType current_year) const;

    static GenericTimeList<TimeType> relative(std::vector<TimeType> const& relative_years);
    static GenericTimeList<TimeType> relative(TimeType relative_year);
    static GenericTimeList<TimeType> relative();
    static GenericTimeList<TimeType> absolute(std::vector<TimeType> const& years);
    static GenericTimeList<TimeType> absolute(TimeType year);
    static GenericTimeList<TimeType> absolute();

    static GenericTimeList<TimeType> last_year();
    static GenericTimeList<TimeType> last_n_years(size_t num_years);

    GenericTimeList<TimeType>& append(TimeType year);
    GenericTimeList<TimeType>& append(std::vector<TimeType> const& year);
    GenericTimeList<TimeType>& append_range(TimeType start, size_t num_years);
    GenericTimeList<TimeType>& append_range_reverse(TimeType start, size_t num_years);

    std::string print() const;

    private:
    std::vector<TimeType> years;
    bool is_relative;
    explicit GenericTimeList(std::vector<TimeType> years, bool relative);
    explicit GenericTimeList(TimeType year, bool relative);
    explicit GenericTimeList(bool relative);
};

using YearList = GenericTimeList<int>;
using TimeList = GenericTimeList<double>;
