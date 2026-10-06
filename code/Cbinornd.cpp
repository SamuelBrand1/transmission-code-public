#include <mex.hpp>
#include <mexAdapter.hpp>
#include <random>
#ifdef DEBUG
    #include <stdexcept>
#endif

class MexFunction : public matlab::mex::Function {
    virtual void operator()(matlab::mex::ArgumentList outputs, matlab::mex::ArgumentList inputs) override {

        matlab::data::TypedArray<double> n_arr = inputs[0];
        matlab::data::TypedArray<double> p_arr = inputs[1];

        size_t num_elems_n = n_arr.getNumberOfElements();
        matlab::data::ArrayDimensions dims_n = n_arr.getDimensions();

        #ifdef DEBUG
            matlab::data::ArrayDimensions dims_p = p_arr.getDimensions();

            if (dims_n != dims_p) {
                throw std::runtime_error("n and p should have the same dimensions");
            }
        #endif

        matlab::data::ArrayFactory array_factory {};

        matlab::data::TypedArray<double> r_arr = array_factory.createArray<double>(dims_n);

        std::default_random_engine rng(std::random_device{}());

        auto n_it = n_arr.begin();
        auto p_it = p_arr.begin();
        auto r_it = r_arr.begin();
        for (; n_it < n_arr.end(); ++n_it, ++p_it, ++r_it) {

            double& n = *n_it;
            double& p = *p_it;
            double& r = *r_it;

            #ifdef DEBUG
                if (n < 0) {
                    throw std::runtime_error("n should be non-negative.");
                }
                if (p < 0 || p > 1) {
                    throw std::runtime_error("p should be in [0,1].");
                }
            #endif

            std::binomial_distribution<int> bino(std::round(n), p);
            r = bino(rng);
        }

        outputs[0] = std::move(r_arr);
    };
};
