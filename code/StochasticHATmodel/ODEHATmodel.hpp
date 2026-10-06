#pragma once
#include "model.hpp"
#include <mex.hpp>
#include <memory>
// #include "MatlabDataArray.hpp"

namespace ODEHATmodel_format {
    void writeOutputs(ModelInstance const& model, matlab::mex::ArgumentList& target, std::vector<int> const& output_years, std::shared_ptr<matlab::engine::MATLABEngine> matlabPtr);

    matlab::data::Array makeClassesTable(matlab::data::ArrayFactory& factory, std::shared_ptr<matlab::engine::MATLABEngine> matlabPtr, std::vector<std::pair<double,State>> const& states);
    matlab::data::Array makeAggregatesTable(matlab::data::ArrayFactory& factory, std::shared_ptr<matlab::engine::MATLABEngine> matlabPtr, UnsampledCasesTable const& cases, PrevalenceTable const& prevalences, std::vector<int> const& years);
    matlab::data::Array makeSampledCasesTable(matlab::data::ArrayFactory& factory, std::shared_ptr<matlab::engine::MATLABEngine> matlabPtr, SampledCasesTable const& cases, std::vector<int> const& years);
    matlab::data::Array makeEventTable(matlab::data::ArrayFactory& factory, std::shared_ptr<matlab::engine::MATLABEngine> matlabPtr, EventTable const& events);
}
