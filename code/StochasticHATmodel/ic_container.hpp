#pragma once
#include <vector>
#include "state.hpp"
#include <cstddef>

struct ICcontainer {

    enum NumICs {UNDECIDED, ONE_ROW, ROW_PER_SAMPLE};
    std::vector<State> ICs;
    NumICs size;

    ICcontainer();

    explicit ICcontainer(State const& state);

    explicit ICcontainer(std::vector<State> const& states);

    State const& getICs(size_t i) const;

    State const& operator[](size_t i) const;

    size_t getSizeNumeric() const;

    NumICs getSizeQualitative() const;

    void push_back(State const& state);
};
