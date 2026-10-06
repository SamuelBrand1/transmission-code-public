#include <mex.hpp>
#include <mexAdapter.hpp>

#include "ODEHATmodel.cpp_outputformat"
#include "model.hpp"
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <assert.h>

#ifdef OVERRIDE_STRATEGY_FILE
    // #include OVERRIDE_STRATEGY_FILE
#else
    #include "read_from_matlab.cpp_strategy"
#endif

std::ofstream out_stream;

class MexFunction : public matlab::mex::Function {
  private:
    std::shared_ptr<matlab::engine::MATLABEngine> matlabPtr = getEngine();

  public:
    void operator()(matlab::mex::ArgumentList outputs, matlab::mex::ArgumentList inputs) override {
        try {
            #ifdef DEBUG_PRINT
                std::cout << "Opened log file\n";
                out_stream = std::ofstream("cpp_log.txt",std::ios_base::app);
                out_stream << "\n\n\n\n\n\n\n\n\n\n<File opened>\n\n\n\n\n\n\n\n\n\n\n";
            #endif

            // Load the model options from the matlab parameters or read it from another file
            #ifndef OVERRIDE_STRATEGY_FILE
                ModelInstance model = read_from_matlab::generateInstance(inputs,out_stream);
                std::vector<int> output_years = read_from_matlab::output_years(inputs);
            #else
                ModelInstance model = override_strategy::generateInstance(inputs);
            #endif

            #ifdef DEBUG_PRINT
                // model.out_stream << model.start_paras.print();
                // model.out_stream << "\n\n@@" << std::to_string(output_years[0]) << ":" << std::to_string(output_years[output_years.size()-1]);
            #endif
            model.run();
            ODEHATmodel_format::writeOutputs(model,outputs,output_years,matlabPtr);
            #ifdef DEBUG_PRINT
                out_stream << "\n\n\n\n\n\n\n\n\n\n<File closed>\n\n\n\n\n\n\n\n\n\n\n" << std::endl;
                std::cout << "Closing log file\n";
            #endif
        } catch (matlab::engine::Exception const&) {
            throw; // rethrow same exception
        } catch (std::exception const& e) {
            throw matlab::engine::Exception(std::string(e.what()));
        } catch (std::string const& e) {
            throw matlab::engine::Exception(e);
        } catch (char* const& e) {
            throw matlab::engine::Exception(std::string(e));
        } catch (...) {
            throw matlab::engine::Exception("Something went wrong, and the exception wasn't thrown properly.");
        }
    };
};
