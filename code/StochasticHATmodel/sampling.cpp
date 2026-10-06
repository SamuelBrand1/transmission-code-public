#include "aggregate.hpp"
#include "rng.hpp"
#include <iostream>

SampledCases UnsampledCases::sample(CurrentParas const& paras, unsigned long const& hash_val) const {

    int people_screened_real_scale = static_cast<int>(round(paras.sampling.scale_model_to_real(NumScreened,year)));
    int population_real_scale = static_cast<int>(round(paras.sampling.scale_model_to_real(paras.pop.N_H,year)));
    double disp_act = (ActiveS + Active1 + Active2 + ActiveFP) > 0 ? paras.sampling.overdispersion.disp_act(people_screened_real_scale)  * (ActiveS+Active1+Active2)/(ActiveS+Active1+Active2+ActiveFP) : 0;
    double disp_pass = paras.sampling.overdispersion.disp_pass(population_real_scale);

    double prob_active_positive = NumScreened > 0 ? static_cast<double>(ActiveS+Active1+Active2+ActiveFP)/NumScreened : 0;

    int SampledActiveTotal = rng.ran_beta_binomial_p_rho(prob_active_positive,disp_act,people_screened_real_scale, hash_val);

    double prob_activeS = (ActiveS+Active1+Active2+ActiveFP) > 0 ? static_cast<double>(ActiveS)/(ActiveS+Active1+Active2+ActiveFP) : 0;
    int SampledActiveTotalS = rng.ran_binomial(prob_activeS,SampledActiveTotal, hash_val + hash_val * 1);
    double prob_active1 = (Active1+Active2+ActiveFP) > 0 ? static_cast<double>(Active1 + paras.sampling.S1_given_FP * ActiveFP)/(Active1+Active2+ActiveFP) : 0;
    int SampledActiveTotal1 = rng.ran_binomial(prob_active1,SampledActiveTotal - SampledActiveTotalS, hash_val + hash_val * 2);
    int SampledActiveTotal2 = SampledActiveTotal - SampledActiveTotalS - SampledActiveTotal1;


    int SampledActiveTrueS = SampledActiveTotalS;
    int SampledActiveFalseS = 0;

    double prob_true1 = (Active1 + paras.sampling.S1_given_FP * ActiveFP) > 0 ? static_cast<double>(Active1)/(Active1 + paras.sampling.S1_given_FP * ActiveFP) : 0;
    int SampledActiveTrue1 = rng.ran_binomial(prob_true1,SampledActiveTotal1, hash_val + hash_val * 3);
    int SampledActiveFalse1 = SampledActiveTotal1 - SampledActiveTrue1;

    double prob_true2 = (Active2 + (1-paras.sampling.S1_given_FP) * ActiveFP) > 0 ? static_cast<double>(Active2)/(Active2 + (1-paras.sampling.S1_given_FP) * ActiveFP) : 0;
    int SampledActiveTrue2 = rng.ran_binomial(prob_true2,SampledActiveTotal2, hash_val + hash_val * 4);
    int SampledActiveFalse2 = SampledActiveTotal2 - SampledActiveTrue2;

    double prob_passive_detect = paras.pop.N_H > 0 ? static_cast<double>(Passive1+Passive2)/paras.pop.N_H : 0;
    int SampledPassiveTotal = rng.ran_beta_binomial_p_rho(prob_passive_detect,disp_pass,population_real_scale, hash_val + hash_val * 5);
    double prob_passive1 = (Passive1+Passive2) > 0 ? static_cast<double>(Passive1)/(Passive1+Passive2) : 0;
    int SampledPassive1 = rng.ran_binomial(prob_passive1,SampledPassiveTotal, hash_val + hash_val * 6);
    int SampledPassive2 = SampledPassiveTotal - SampledPassive1;

    double prob_die = paras.pop.N_H > 0 ? static_cast<double>(Deaths)/paras.pop.N_H : 0;
    int SampledDeaths = rng.ran_binomial(prob_die,population_real_scale, hash_val + hash_val * 7);


    int SampledActiveSTS = 0;
    int SampledActiveST1 = 0;
    int SampledActiveST2 = 0;
    int SampledActiveSTSFP = 0;
    int SampledActiveST1FP = 0;
    int SampledActiveST2FP = 0;

    if (paras.active.screen_and_treat) {

        // Divide the population at model scale to get the probability of showing as an ST positive, then sample from the real scale number of people screened.
        SampledActiveSTS = SampledActiveTrueS + rng.ran_binomial(static_cast<double>(ActiveTTS - ActiveS)/NumScreened,people_screened_real_scale, hash_val + hash_val * 8);
        SampledActiveST1 = SampledActiveTrue1 + rng.ran_binomial(static_cast<double>(ActiveTT1 - Active1)/NumScreened,people_screened_real_scale, hash_val + hash_val * 9);
        SampledActiveST2 = SampledActiveTrue2 + rng.ran_binomial(static_cast<double>(ActiveTT2 - Active2)/NumScreened,people_screened_real_scale, hash_val + hash_val * 10);

        // Get the total number of ST false positives
        int SampledActiveSTFP = rng.ran_binomial(1 - paras.active.specificityRDT,people_screened_real_scale, hash_val + hash_val * 11);

        // Split up into different
        SampledActiveSTSFP = 0;
        SampledActiveST1FP = rng.ran_binomial(paras.sampling.S1_given_FP,SampledActiveSTFP - SampledActiveSTSFP, hash_val + hash_val * 12);
        SampledActiveST2FP = SampledActiveSTFP - SampledActiveST1FP - SampledActiveSTSFP;
    }

    return SampledCases(
        year,
        SampledActiveTrueS,
        SampledActiveTrue1,
        SampledActiveTrue2,
        SampledActiveFalseS,
        SampledActiveFalse1,
        SampledActiveFalse2,
        SampledActiveSTS,
        SampledActiveST1,
        SampledActiveST2,
        SampledActiveSTSFP,
        SampledActiveST1FP,
        SampledActiveST2FP,
        SampledPassive1,
        SampledPassive2,
        SampledDeaths
    );
}
