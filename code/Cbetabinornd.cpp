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
        matlab::data::TypedArray<double> rho_arr = inputs[2];
        size_t num_elems_n = n_arr.getNumberOfElements();
        matlab::data::ArrayDimensions dims_n = n_arr.getDimensions();

        #ifdef DEBUG
            matlab::data::ArrayDimensions dims_p = p_arr.getDimensions();
            matlab::data::ArrayDimensions dims_rho = rho_arr.getDimensions();

            if (dims_n != dims_p || dims_n != dims_rho) {
                throw std::runtime_error("n, p, and rho should have the same dimensions");
            }
        #endif

        matlab::data::ArrayFactory array_factory {};

        matlab::data::TypedArray<double> r_arr = array_factory.createArray<double>(dims_n);

        std::default_random_engine rng(std::random_device{}());

        auto n_it = n_arr.begin();
        auto p_it = p_arr.begin();
        auto rho_it = rho_arr.begin();
        auto r_it = r_arr.begin();
        for (; n_it < n_arr.end(); ++n_it, ++p_it, ++rho_it, ++r_it) {

            double& n = *n_it;
            double& p = *p_it;
            double& rho = *rho_it;
            double& r = *r_it;

            #ifdef DEBUG
                if (n < 0) {
                    throw std::runtime_error("n should be non-negative.");
                }
                if (p < 0 || p > 1) {
                    throw std::runtime_error("p should be in [0,1].");
                }
                if (rho < 0 || rho > 1) {
                    throw std::runtime_error("rho should be in [0,1].");
                }
            #endif

            if (n == 0 || p == 0) {
                r = 0;
            }
            else if (rho == 0) {
                std::binomial_distribution<int> bino(n, p);
                r = bino(rng);
            }
            else {
                std::gamma_distribution<double> gamma1(p * (1 / rho - 1), 1), gamma2((1 - p) * (1 / rho - 1), 1);
                std::binomial_distribution<int> bino(n, 1 / (1 + gamma2(rng) / gamma1(rng)));
                r = bino(rng);
            }
        }

        outputs[0] = std::move(r_arr);
    };
};
