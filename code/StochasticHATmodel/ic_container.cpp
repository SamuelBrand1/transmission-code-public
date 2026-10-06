#include "ic_container.hpp"
#include <string>

ICcontainer::ICcontainer() : ICs({}), size(UNDECIDED) {}

ICcontainer::ICcontainer(State const& state) : ICs({state}), size(ONE_ROW) {}

ICcontainer::ICcontainer(std::vector<State> const& states) : ICs(states), size(ROW_PER_SAMPLE) {}

State const& ICcontainer::getICs(size_t i) const {
    switch (size) {
    case ONE_ROW:
        return ICs[0];
    case ROW_PER_SAMPLE:
        if (i >= ICs.size()) {
            throw std::string("There aren't that many elements");
        }
        return ICs[i];
    case UNDECIDED:
        throw std::string("Indexing into an empty ICContainer");
    }
    throw std::string("Unknown error in ICContainer");
}

State const& ICcontainer::operator[](size_t i) const {
    return getICs(i);
}

size_t ICcontainer::getSizeNumeric() const {
    return ICs.size();
}

ICcontainer::NumICs ICcontainer::getSizeQualitative() const {
    return size;
}

void ICcontainer::push_back(State const& state) {
    ICs.push_back(state);
    size = ROW_PER_SAMPLE;
}
