#include "rng.hpp"

int RNG_Factory::ran_poisson(double mu, unsigned long hash_val) {
    if (hash_val > 0){
        seed(hash_val);
    }
    return gsl_ran_poisson(generator, mu);
}
int RNG_Factory::ran_hypergeometric(int n1, int n2, int t, unsigned long hash_val) {
    // Set the random seed (unless hash_val=0, which implies not using hashing)
    if (hash_val > 0){
        seed(hash_val);
    }
    // return gsl_ran_hypergeometric(generator, n1, n2, t);

    //Changed to use a specific gsl method for hypergeometrics

    const unsigned int n = n1 + n2;

    unsigned int i = 0;
    unsigned int a = n1;
    unsigned int b = n1 + n2;
    unsigned int k = 0;

    if (t > n)
        {
        t = n ;
        }

    for (i = 0 ; i < t ; i++)
    {
        double u = gsl_rng_uniform(generator) ;
        
        if (b * u < a)
        {
            k++ ;
            if (k == n1)
            return k ;
            a-- ;
        }
        b-- ;
    }
    return k;
}
int RNG_Factory::ran_binomial(double p, int n, unsigned long hash_val) {
    // Set the random seed (unless hash_val=0, which implies not using hashing)
    if (hash_val > 0){
        seed(hash_val);
    }
    // return gsl_ran_binomial(generator, p, n);

    //Changed to use a specific gsl method for binomial

    int BINV_CUTOFF  = 110;

    int ix;                       /* return value */
    int flipped = 0;
    double q, s, np;

    if (n == 0)
        return 0;

    if (p > 0.5)
        {
        p = 1.0 - p;              /* work with small p */
        flipped = 1;
        }

    if (p == 0)
        return n*flipped;

    q = 1 - p;
    s = p / q;
    np = n * p;

    if (np > 30){
        ix = std::round(gsl_ran_gaussian(generator,std::sqrt(np*q)) + np);
        return (flipped) ? (n - ix) : (unsigned int)ix;
    }


    /* Inverse cdf logic for small mean (BINV in K+S) */

        double f0 = gsl_pow_int(q, n);   /* f(x), starting with x=0 */

        if (f0 == 0){
            if (np > 20){
                ix = std::round(gsl_ran_gaussian(generator,std::sqrt(np*q)) + np);
            }
            else{
                ix = ran_poisson(np, hash_val);
            }
            return (flipped) ? (n - ix) : (unsigned int)ix;
        }

        while (1)
        {
            /* This while(1) loop will almost certainly only loop once; but
            * if u=1 to within a few epsilons of machine precision, then it
            * is possible for roundoff to prevent the main loop over ix to
            * achieve its proper value.  following the ranlib implementation,
            * we introduce a check for that situation, and when it occurs,
            * we just try again.
            */

            double f = f0;
            double u = gsl_rng_uniform(generator);

            for (ix = 0; ix <= BINV_CUTOFF; ++ix)
            {
                if (u < f){
                    return (flipped) ? (n - ix) : (unsigned int)ix;
                }
                u -= f;
                /* Use recursion f(x+1) = f(x)*[(n-x)/(x+1)]*[p/(1-p)] */
                f *= s * (n - ix) / (ix + 1);
            }

            /* It should be the case that the 'goto Finish' was encountered
            * before this point was ever reached.  But if we have reached
            * this point, then roundoff has prevented u from decreasing
            * all the way to zero.  This can happen only if the initial u
            * was very nearly equal to 1, which is a rare situation.  In
            * that rare situation, we just try again.
            *
            * Note, following the ranlib implementation, we loop ix only to
            * a hardcoded value of SMALL_MEAN_LARGE_N=110; we could have
            * looped to n, and 99.99...% of the time it won't matter.  This
            * choice, I think is a little more robust against the rare
            * roundoff error.  If n>LARGE_N, then it is technically
            * possible for ix>LARGE_N, but it is astronomically rare, and
            * if ix is that large, it is more likely due to roundoff than
            * probability, so better to nip it at LARGE_N than to take a
            * chance that roundoff will somehow conspire to produce an even
            * larger (and more improbable) ix.  If n<LARGE_N, then once
            * ix=n, f=0, and the loop will continue until ix=LARGE_N.
            */
        }

}
int RNG_Factory::ran_beta_binomial_alpha_beta(double a, double b, int n, unsigned long hash_val) {
    // Now uses ran_beta and ran_binomial instead of calling gsl directly
    double prob = ran_beta(a, b, hash_val*2);
    return ran_binomial(prob, n, hash_val);
}

double RNG_Factory::ran_beta(double a, double b, unsigned long hash_val) {
    // Added this to have a version of the beta that uses hashing
    // Set the random seed (unless hash_val=0, which implies not using hashing)
    if (hash_val > 0){
        seed(hash_val);
    }
    return gsl_ran_beta(generator,a,b);
};

int RNG_Factory::ran_beta_binomial_p_rho(double p, double rho, int n, unsigned long hash_val) {
    // Now uses ran_beta and ran_binomial instead of calling gsl directly
    double prob;
    if (rho == 0) {
        prob = p;
    } else if (rho == 1) {
        prob = ran_binomial(p, 1, hash_val*2);
    } else {
        double a = p * (1 / rho - 1);
        double b = (1-p) * (1 / rho - 1);
        prob = ran_beta(a, b, hash_val*2);
    }
    return ran_binomial(prob, n, hash_val);
}


int RNG_Factory::ran_summed_bernoulli(double rate, int n, unsigned long hash_val) {
    // Set the random seed (unless hash_val=0, which implies not using hashing)
    if (hash_val > 0){
        seed(hash_val);
    }
    // check there is at least 1 individual in the class
    if (n < 1){
        return 0;
    }else{
        // sum n bernoullis
        int i;
        int successes = 0;
        double p = 1 - exp(-rate);
        for (i = 0; i < n; ++i) {
            successes += gsl_ran_bernoulli(generator,p);
        }
        return successes;
    }
};

int RNG_Factory::ran_summed_truncated_bernoulli(double rate, int n, unsigned long hash_val) {
    // Set the random seed (unless hash_val=0, which implies not using hashing)
    if (hash_val > 0){
        seed(hash_val);
    }
    // check there is at least 1 individual in the class
    if (n < 1){
        return 0;
    }

    // set the maximum amount of events
    int m = 100;

    // for smaller compartments, we can still use regular bernoulli
    if (n <= 2*m){
        return ran_summed_bernoulli(rate, n, hash_val*2);
    }


    int i;
    int successes = 0;
    double p = 1 - exp(-rate);
    // determine the mth smallest uniform value
    double r_m = gsl_ran_beta(generator,m, n+1-m);

    if (hash_val > 0){
        seed(hash_val*2);
    }

    double R = 0;

    for (i = 1; i < m; ++i) {
        // determine the other m-1 smallest uniforms
        R = r_m * gsl_rng_uniform(generator);
        //convert uniforms to bernoulli and sum them
        successes += 1*(R<p);
    }
    successes += 1*(r_m<p);
    return successes;

};

RNG_Factory::RNG_Factory() : generator(gsl_rng_alloc(gsl_rng_taus2)) {}

void RNG_Factory::seed(unsigned long seed) const {
    gsl_rng_set(generator, seed);
}

RNG_Factory rng;

unsigned long RNG_Factory::calculate_hash(int const &t, int const &Salt, int const &event_num)
{
    // Hashing function
    unsigned long prime1 = 98610401689; //Three large prime numbers for hashing
    unsigned long prime2 = 3086358019;
    unsigned long prime3 = 2147483647;

    unsigned long myhash = (Salt * prime1) ^ ((t+999) * prime3);
    myhash = (myhash + (event_num * prime2)) ^ ((myhash >> 6));
    myhash = myhash + 1;
    // ensure we return a non-zero value
    return myhash;
}
