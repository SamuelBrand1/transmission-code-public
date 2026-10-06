#include "timelist.hpp"
#include <vector>
#include <algorithm>
#include <numeric>

template <typename TimeType>
GenericTimeList<TimeType>::GenericTimeList(std::vector<TimeType> years, bool is_relative) : years(years), is_relative(is_relative) {}
template <typename TimeType>
GenericTimeList<TimeType>::GenericTimeList(TimeType year, bool is_relative) : GenericTimeList<TimeType>(std::vector<TimeType>{year},is_relative) {}
template <typename TimeType>
GenericTimeList<TimeType>::GenericTimeList(bool is_relative) : GenericTimeList<TimeType>(std::vector<TimeType>{},is_relative) {}

template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::relative(std::vector<TimeType> const& relative_years) {
    if (std::any_of(relative_years.begin(), relative_years.end(),[&](TimeType relative_year) {return relative_year > 0;})) {
        throw std::string("Can't read the future");
    }
    return GenericTimeList<TimeType>(relative_years,true);
}
template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::relative(TimeType relative_year) {
    if (relative_year > 0) throw std::string("Can't read the future");
    return GenericTimeList<TimeType>(relative_year,true);
}
template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::relative() {
    return GenericTimeList<TimeType>(true);
}
template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::absolute(std::vector<TimeType> const& years) {
    return GenericTimeList<TimeType>(years,false);
}
template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::absolute(TimeType year) {
    return GenericTimeList<TimeType>(year,false);
}
template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::absolute() {
    return GenericTimeList<TimeType>(false);
}

template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::last_year() {
    return last_n_years(1);
}
template <typename TimeType>
GenericTimeList<TimeType> GenericTimeList<TimeType>::last_n_years(size_t num_years) {
    return GenericTimeList<TimeType>::relative().append_range_reverse(-1,num_years);
}

template <typename TimeType>
std::vector<TimeType> GenericTimeList<TimeType>::get_vals(TimeType current_year) const {
    if (is_relative) {
        std::vector<TimeType> out_years;
        out_years.reserve(years.size());
        std::transform(years.begin(),years.end(),std::back_inserter(out_years),[=](TimeType relative_year){return relative_year + current_year;});
        return out_years;
    } else {
        return years;
    }
}

template <typename TimeType>
GenericTimeList<TimeType>& GenericTimeList<TimeType>::append(TimeType new_year) {
    years.push_back(new_year);
    return *this;
}
template <typename TimeType>
GenericTimeList<TimeType>& GenericTimeList<TimeType>::append(std::vector<TimeType> const& new_years) {
    years.insert(years.end(),new_years.begin(),new_years.end());
    return *this;
}
template <typename TimeType>
GenericTimeList<TimeType>& GenericTimeList<TimeType>::append_range(TimeType start_year, size_t num_years) {
    size_t new_size = years.size()+num_years;
    years.reserve(new_size);
    auto old_end_it = years.end();
    years.resize(new_size);
    std::iota(old_end_it,years.end(),start_year);
    return *this;
}
template <typename TimeType>
GenericTimeList<TimeType>& GenericTimeList<TimeType>::append_range_reverse(TimeType start_year, size_t num_years) {
    append_range(start_year - static_cast<int>(num_years) + 1,num_years);
    return *this;
}

template <typename TimeType>
std::string GenericTimeList<TimeType>::print() const {
    std::string yearsString = "[";
    bool first_year = true;
    for (TimeType year: years) {
        yearsString += std::string(first_year ? "" : ", ") + std::to_string(year);
        first_year = false;
    }
    yearsString += "]";
    if (is_relative) {
        yearsString += " (relative)";
    }
    return yearsString;
}

template struct GenericTimeList<int>;
template struct GenericTimeList<double>;
