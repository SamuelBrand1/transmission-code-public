#pragma once
#include "model.hpp"

#include <mex.hpp>
#include <mexAdapter.hpp>

namespace read_from_matlab {
    ModelInstance generateInstance(matlab::mex::ArgumentList inputs,std::ostream& out_stream);
    std::vector<int> output_years(matlab::mex::ArgumentList inputs);

    ICcontainer loadICs(matlab::data::Array const& ics_matlab_argument, size_t num_realisations);
    ICcontainer loadICs(matlab::data::StructArray const& ics_matlab_struct_array, size_t num_realisations);
    ICcontainer loadICs(matlab::data::CellArray const& ics_matlab_cellarray, size_t num_realisations);

    CurrentParas findStartParas(
        double start_time,
        matlab::data::TypedArray<double> meff_array,
        matlab::data::StructArray data_array,
        matlab::data::StructArray paras_array,
        matlab::data::StructArray strategy_array,
        TimeTriggerList& time_triggers,
        std::vector<std::shared_ptr<TimeTrigger>>& vc_activate_triggers,
        std::ostream& out_stream,
        bool& fast_forward_after_no_infection
    );


    std::vector<std::shared_ptr<TimeTrigger>> makeScreeningTriggers(
        matlab::data::StructArray const& data_matlab_array,
        matlab::data::StructArray const& paras_matlab_array,
        matlab::data::StructArray const& strat_matlab_array,
        std::ostream& out_stream
    );

    void makeReactiveTriggers(
        std::shared_ptr<TimeTriggerList> main_time_trigger_list,
        std::shared_ptr<UnsampledCaseTriggerList> main_case_trigger_list,
        std::shared_ptr<SampledCaseTriggerList> main_sampled_case_trigger_list,
        matlab::data::StructArray const& data_matlab_array,
        matlab::data::StructArray const& paras_matlab_array,
        matlab::data::StructArray const& strat_matlab_array,
        matlab::data::StructArray const& reactive_matlab_array,
        std::vector<std::shared_ptr<TimeTrigger>> const& screening_triggers,
        std::vector<std::shared_ptr<TimeTrigger>> const& vc_activate_triggers,
        const size_t num_realisations,
        std::ostream& out_stream
    );
}
