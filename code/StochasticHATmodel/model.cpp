#include "model.hpp"
#include "rng.hpp"
#include <algorithm>
#include <iostream>
#include <numeric>

void ModelInstance::run() {
    rng.seed(seed);

    #ifdef DEBUG_PRINT
        out_stream << "\n\n\n================================================================================\n\n";
        out_stream << "\n\n\nNew Run\n\n\n\n\n";
        out_stream << std::string(40,'#') + std::string("\n\nShowing Triggers\n");
        for (std::shared_ptr<TimeTrigger> t : time_triggers->triggers) {
            out_stream << t->print(true) + "\n\n";
        }
        for (std::shared_ptr<UnsampledCaseTrigger> t : case_triggers->triggers) {
            out_stream << t->print(true) + "\n\n";
        }
        for (std::shared_ptr<SampledCaseTrigger> t : sampled_case_triggers->triggers) {
            out_stream << t->print(true) + "\n\n";
        }
        out_stream << "\n\n\n";
    #endif

    for (size_t i_realisation = 0; i_realisation < num_realisations; ++i_realisation) {
        // Calculate the salt value for this realisation, used for hashing
        int Salt = static_cast<int>(base_salt * num_realisations + i_realisation);


        #ifdef DEBUG_PRINT
            out_stream << "\n\n\n#=================#\n# New Realisation #\n#=================#\n\n\n\n";
        #endif

        reset();

        ModelState model_state(start_time,initial_conditions[i_realisation],start_paras,i_realisation);
        ModelAggregates model_aggregates(start_time,end_time);
        state_ptr = &model_state;
        agg_ptr = &model_aggregates;

        model_aggregates.state_table.push_back(std::pair<double,State>(start_time, initial_conditions[i_realisation]));

        double overrun_time = 0;

        while (model_state.time < end_time) {
            model_state.year = static_cast<int>(floor(model_state.time));

            #ifdef DEBUG_PRINT
                out_stream << "\n\n\n\n" << std::to_string(model_state.time) << "\n" << model_state.paras.print() << std::endl;

                out_stream << std::string("\n\nChecking Triggers as at t=") + std::to_string(model_state.time) << std::endl;
            #endif

            bool eliminated_before_triggers = model_state.state.isEliminated();
            bool eliminated_before_triggers_human = model_state.state.isEliminated(true,false);
            bool eliminated_before_triggers_animal = model_state.state.isEliminated(false,true);

            auto time_triggers_to_execute_now = time_triggers->getTriggers(model_state.time);

            UnsampledCases new_cases(model_state.year);

            if (std::any_of(
                time_triggers_to_execute_now.begin(),
                time_triggers_to_execute_now.end(),
                [](std::shared_ptr<TimeTrigger> trigger){return trigger->priority == Priority::PRE_PRE_ACTIVATE_TRIGGERS;}
            )) {
                for (std::shared_ptr<TimeTrigger> time_trigger : time_triggers_to_execute_now) {
                    if (time_trigger->priority != Priority::PRE_PRE_ACTIVATE_TRIGGERS) {
                        continue;
                    } else {
                        #ifdef DEBUG_PRINT
                            out_stream << std::string("\nChecking trigger:\n") + time_trigger->print(time_trigger->active) + "\n";
                        #endif
                        new_cases += time_trigger->execute(model_state,model_aggregates, out_stream);
                    }
                }

                time_triggers_to_execute_now = time_triggers->getTriggers(model_state.time);

                for (std::shared_ptr<TimeTrigger> time_trigger : time_triggers_to_execute_now) {
                    if (time_trigger->priority == Priority::PRE_PRE_ACTIVATE_TRIGGERS) {
                        continue;
                    } else {
                        #ifdef DEBUG_PRINT
                            out_stream << std::string("\nChecking trigger:\n") + time_trigger->print(time_trigger->active) + "\n";
                        #endif

                        new_cases += time_trigger->execute(model_state,model_aggregates, out_stream);
                    }
                }

                #ifdef DEBUG_PRINT
                    out_stream << "Reloading triggers\n";
                #endif
            } else {
                for (std::shared_ptr<TimeTrigger> time_trigger : time_triggers_to_execute_now) {

                    #ifdef DEBUG_PRINT
                        out_stream << std::string("\nChecking trigger:\n") + time_trigger->print(time_trigger->active) + "\n";
                    #endif

                    new_cases += time_trigger->execute(model_state,model_aggregates, out_stream);
                }
            }

            // If new cases are detected, run the case triggers on these

            #ifdef DEBUG_PRINT
            {

                int num_cases = new_cases.total_cases(true,true);
                if (num_cases) {
                    out_stream << num_cases << " cases detected in TimeTriggers, of which " << (new_cases.ActiveFP+new_cases.ActiveTTFP) << " are false positives.\n";
                }
                for (std::shared_ptr<UnsampledCaseTrigger> case_trigger : case_triggers->triggers) {
                    out_stream << std::string("\nChecking case trigger:\n") + case_trigger->print(case_trigger->active) + "\n";
                }
            }
            #endif

            const UnsampledCases secondary_cases = case_triggers->executeRecursively(new_cases,model_state,model_aggregates,out_stream);

            #ifdef DEBUG_PRINT
            {
                int num_secondary_cases = secondary_cases.total_cases();
                if (num_secondary_cases) {
                    out_stream << "which caused " << num_secondary_cases << " secondary cases on which the same triggers were run again.\n";
                }
            }
            #endif

            new_cases += secondary_cases;

            model_aggregates.cases_table[model_state.year] += new_cases;

            double next_time = time_triggers->getNextTime(model_state.time);

            #ifdef DEBUG_PRINT
                out_stream << std::string("\n\nNext time trigger is at t=") + std::to_string(next_time) + "\n";
            #endif

            // Make sure we break on the turn of the year
            if (floor(next_time) > model_state.time) next_time = floor(model_state.time) + 1;
            // Make sure we break at the end of the sumulation
            if (next_time > end_time) next_time = end_time;

            #ifdef DEBUG_PRINT
                out_stream << std::string("Simulating from t=") + std::to_string(model_state.time) + " to " + std::to_string(next_time) + "\n";
            #endif

            // Record any elimination that happened in the triggers
            if (!eliminated_before_triggers && model_state.state.isEliminated()) {
                model_aggregates.event_table.add(EliminationEvent(model_state.time,EliminationEvent::Category::BOTH));
            }
            if (!eliminated_before_triggers_human && model_state.state.isEliminated(true,false)) {
                model_aggregates.event_table.add(EliminationEvent(model_state.time,EliminationEvent::Category::HUMAN));
            }
            if (!eliminated_before_triggers_animal && model_state.state.isEliminated(false,true)) {
                model_aggregates.event_table.add(EliminationEvent(model_state.time,EliminationEvent::Category::ANIMAL));
            }

            simulate_dynamics(model_state.time,next_time,overrun_time,tau,*this, Salt, reproducible_method);

            model_aggregates.state_table.push_back(std::pair<double,State>(next_time, model_state.state));

            // If we're at the end of the year, do the sampling for this year, then run the SampledCaseTriggers on the output
            if (next_time == floor(next_time)) {
                unsigned long hash_val_for_sampling = 0;
                // Set the hash value used for random seeds (unless hash_val=0, which implies not using hashing)
                if (reproducible_method){
                    hash_val_for_sampling = rng.calculate_hash(int(next_time),Salt, 40);
                }
                model_aggregates.sampled_cases_table[model_state.year] = model_aggregates.cases_table[model_state.year].sample(model_state.paras, hash_val_for_sampling);
                SampledCases const& this_years_sampled_cases = model_aggregates.sampled_cases_table[model_state.year];

                #ifdef DEBUG_PRINT
                {
                    UnsampledCases const& this_years_unsampled_cases = model_aggregates.cases_table[model_state.year];
                    int num_unsampled_cases = this_years_unsampled_cases.total_cases(true,true);
                    int num_sampled_cases = this_years_sampled_cases.total_cases(true,true);
                    out_stream << num_unsampled_cases << " unsampled cases this year, of which " << (this_years_unsampled_cases.ActiveFP+this_years_unsampled_cases.ActiveTTFP) << " are false positives.\n";
                    out_stream << num_sampled_cases << " sampled cases this year, of which " << (this_years_sampled_cases.ActiveFP+this_years_sampled_cases.ActiveTTFP) << " are false positives.\n";
                    for (std::shared_ptr<SampledCaseTrigger> sampled_case_trigger : sampled_case_triggers->triggers) {
                        out_stream << std::string("\nChecking sampled case trigger:\n") + sampled_case_trigger->print(sampled_case_trigger->active) + "\n";
                    }
                }
                #endif

                UnsampledCases new_cases_from_sample_triggers = sampled_case_triggers->execute(this_years_sampled_cases,model_state,model_aggregates,out_stream);

                // There should not be any new cases from the SampledCaseTriggers. This violates a bunch of model assumptions.
                // If this happens, we panic!
                if (new_cases_from_sample_triggers) throw std::string("Sampled Case Triggers should NOT generate cases (and one just did). They are only run at the end of the year after the sampling process, and so should only really be used for adjusting parameters or enabling/disabling other triggers. Put it in a normal CaseTrigger or redesign the sampling process(!) - Sam");
            }

            model_state.time = next_time;
        }
        model_aggregates.state_table.push_back(std::pair<double,State>(end_time, model_state.state));

        cases_outputs.push_back(model_aggregates.cases_table);
        sampled_cases_outputs.push_back(model_aggregates.sampled_cases_table);
        prevalence_outputs.push_back(model_aggregates.prevalence_table);
        state_outputs.push_back(model_aggregates.state_table);
        event_outputs.push_back(model_aggregates.event_table);

        // Effect::event_table_ptr = nullptr;
        state_ptr = nullptr;
        agg_ptr = nullptr;

        #ifdef DEBUG_PRINT
            out_stream << "Final paras: \n" << model_state.paras.print();
        #endif
    }
}

template <typename TriggerSharedPointer>
inline void erase_non_persistent_triggers(std::list<TriggerSharedPointer>& list, std::ostream& out_stream) {
    list.remove_if(
        [&](TriggerSharedPointer const& trigger){
            #ifdef DEBUG_PRINT
                if(!trigger->persist_on_reset) out_stream << "Deleting trigger: " << trigger->name << ".\n";
            #endif
            return !trigger->persist_on_reset;
        }
    );
}

void ModelInstance::reset() {

    #ifdef DEBUG_PRINT
        out_stream << "Resetting triggers\n";
    #endif

    erase_non_persistent_triggers(time_triggers->triggers,out_stream);
    for (std::shared_ptr<Trigger> trigger : time_triggers->triggers) {
        trigger->reset();
    }
    erase_non_persistent_triggers(case_triggers->triggers,out_stream);
    for (std::shared_ptr<Trigger> trigger : case_triggers->triggers) {
        trigger->reset();
    }
    erase_non_persistent_triggers(sampled_case_triggers->triggers,out_stream);
    for (std::shared_ptr<Trigger> trigger : sampled_case_triggers->triggers) {
        trigger->reset();
    }
}

ModelInstance::ModelInstance(
    CurrentParas    const& start_paras,
    ICcontainer     const& initial_conditions,
    double          const  start_time,
    double          const  end_time,
    size_t          const  num_realisations,
    double          const  tau,
    bool            const  legacy_annual_passive_values,
    long            const  seed,
    int             const  base_salt,
    bool            const  reproducible_method,
    bool            const  fast_forward_after_no_infection,
    RNG_Factory     const& rng,
    std::shared_ptr<TimeTriggerList> const& time_triggers,
    std::shared_ptr<UnsampledCaseTriggerList> const& case_triggers,
    std::shared_ptr<SampledCaseTriggerList> const& sampled_case_triggers,
    std::ostream         & out_stream
) :
    start_paras(start_paras),
    initial_conditions(initial_conditions),
    start_time(start_time),
    end_time(end_time),
    num_realisations(num_realisations),
    tau(tau),
    legacy_annual_passive_values(legacy_annual_passive_values),
    seed(seed),
    base_salt(base_salt),
    reproducible_method(reproducible_method),
    fast_forward_after_no_infection(fast_forward_after_no_infection),
    rng(rng),
    time_triggers(time_triggers),
    case_triggers(case_triggers),
    sampled_case_triggers(sampled_case_triggers),
    out_stream(out_stream),
    state_ptr{nullptr},
    agg_ptr(nullptr),
    cases_outputs {},
    sampled_cases_outputs{},
    prevalence_outputs {},
    event_outputs {},
    state_outputs {}
{
    for (std::shared_ptr<Trigger> trigger : time_triggers->triggers) {
        trigger->persist_on_reset = true;
    }
    for (std::shared_ptr<Trigger> trigger : case_triggers->triggers) {
        trigger->persist_on_reset = true;
    }
    for (std::shared_ptr<Trigger> trigger : sampled_case_triggers->triggers) {
        trigger->persist_on_reset = true;
    }
}


void simulate_dynamics(
    double                 const& start_time,
    double                      & end_time, // Not taken as a const reference so that we can modify it safely
    double                        overrun_time,
    double                 const& tau,
    ModelInstance          const& model_instance,
    int                    const& Salt,
    bool                   const& reproducible_method
) {
    ModelState& model_state = *model_instance.state_ptr;
    ModelAggregates& model_aggregates = *model_instance.agg_ptr;

    State& state = model_state.state;
    CurrentParas& paras = model_state.paras;

    UnsampledCases& cases = model_aggregates.cases_table[model_state.year];

    Prevalence prevalence(model_state.year,start_time,end_time);

    #ifdef DEBUG_PRINT
        int cases_before = cases.total_cases(true,true);
        model_instance.out_stream << "Cases so far this year at start of dynamic process: " << cases_before << "\n";
    #endif

    if (model_instance.fast_forward_after_no_infection && state.isEliminated()) {
        // invalidate the vector state because we've hit EoI
        state.blankVectors();
        model_aggregates.state_table.push_back({end_time,state});
        model_aggregates.prevalence_table[model_state.year] += prevalence;
        return;
    }

    std::array<double, num_pop_classes> k = {
        paras.pop.k1, paras.pop.k2, paras.pop.k3, paras.pop.k4, paras.pop.k_A, 1
    };

    double scale_k = (paras.pop.k1+paras.pop.k3)+paras.dynamic.r*(paras.pop.k2+paras.pop.k4);
    double scale_f = (1 - paras.pop.f_A - paras.pop.f_H)/(paras.pop.f_A + paras.pop.f_H);
    double s_A = paras.pop.f_A * scale_k *
        (1 + scale_f)/
        (paras.pop.k_A*(1-paras.pop.f_A)*(1-paras.pop.f_A*scale_f/(1-paras.pop.f_A)));
    double s_N = (scale_k+paras.pop.k_A*s_A) * scale_f;

    std::array<double,num_pop_classes> s_bitepref = {
        1., paras.dynamic.r, 1., paras.dynamic.r, s_A, s_N
    };

    std::array<int,num_pop_classes> N_H;
    std::array<double,num_pop_classes> f;
    double sum_f = 0;
    for (size_t i = 0; i < num_pop_classes; ++i) {
        N_H[i] =
            state.S_H[i] +
            state.E_H[i] +
            state.IS_H[i] +
            state.I1_H[i] +
            state.I2_H[i] +
            state.R_H[i];

        f[i] = s_bitepref[i]*k[i];
        sum_f += f[i];
    }

    for (size_t i = 0; i < num_pop_classes; ++i) {
        f[i] /= sum_f; // Normalise our f vector
    }

    double PersonYrs1_accumulator = 0, PersonYrs2_accumulator = 0, PersonYrsS_accumulator = 0, AnimalYrs_accumulator = 0;
    double totalPrev_H_accumulator = 0, totalPrev_S_accumulator = 0, totalPrev_A_accumulator = 0;
    double totalPrev_V_accumulator = 0, totalPrev_Vsal_accumulator = 0, infection_accumulator = 0;

    int num_steps = 0;

    // Stop if there is less than half a 'day' left before the end of the period.
    for (double t = start_time + overrun_time; t + tau/(365*2) < end_time; t += tau/365) {
        ++num_steps;

        // Save the current state at the start of every 'day'
        model_aggregates.state_table.push_back({t, state});

        // Remembe this state so we can use it when estimating the prevalences later
        State state_at_start_of_day = state;

        // For legacy reasons, we need to support using stepped passive values
        const double time_for_passive_purposes =
            model_instance.legacy_annual_passive_values ?
                model_state.year
            :
                t;

        // ***************************************************
        // * Calculate the number of human and vector events *
        // * - Humans                                        *
        // ***************************************************

        std::array<double,num_pop_classes>
            rate_new_infection,
            rate_progress_E_to_I1,
            rate_die_naturally_E,
            rate_progress_I1_to_I2,
            rate_die_naturally_I1,
            // rate_passive_or_unnatural_death_I2, //not used in new approach - split up
            rate_passive_I2,
            rate_unnatural_death_I2,
            rate_die_naturally_I2,
            rate_die_naturally_R_or_lose_immunity,
            rate_passive_I1,
            rate_progress_E_to_IS,
            rate_progress_IS_to_I1,
            rate_die_naturally_or_self_cure_IS;
        std::array<int,num_pop_classes>
            events_new_infection,
            events_progress_E_to_I1,
            events_die_naturally_E,
            events_progress_I1_to_I2,
            events_die_naturally_I1,
            // events_passive_or_unnatural_death_I2, //not used in new approach - split up
            events_passive_I2,
            events_unnatural_death_I2,
            events_die_naturally_I2,
            events_die_naturally_R_or_lose_immunity,
            events_passive_I1,
            events_progress_E_to_IS,
            events_progress_IS_to_I1,
            events_die_naturally_or_self_cure_IS;

        for (size_t i = 0; i < num_pop_classes; ++i) {
            double sigma = (i < 5) ? paras.dynamic.sigma_H             : 0; // TODO: Read in sigma_A. Although as it currently stands, sigma_A is always equal to sigma_H.
            double gamma = (i < 4) ? paras.passive.gamma_H(time_for_passive_purposes) : 0;
            double eta   = (i < 4) ? paras.passive.eta_H(time_for_passive_purposes)   : 0;
            double phi   = (i < 4) ? paras.dynamic.phi_H               : 0;
            double omega = (i < 4) ? paras.dynamic.omega_H             : 0;
            double mu    = (i < 4) ? paras.dynamic.mu_H                : paras.dynamic.mu_A;
            double dNH = N_H[i] > 0 ? N_H[i] : 1;
            // Asymptomatic params
            double omega_IB = (i < 4) ? paras.dynamic.omega_IB: 0;
            double omega_IS = (i < 4) ? paras.dynamic.omega_IS: 0;
            double p_BS     = (i < 4) ? paras.dynamic.p_BS    : 1;
            double theta    = (i < 4) ? paras.dynamic.theta   : 0;

            // Check if the reproducible method is being used
            if (reproducible_method) {
                // If it is, then we draw individual rates
                rate_new_infection[i] = (state.I_V_weighted(model_state.vc_state.getInfectionCoverage(t))*paras.dynamic.alpha*paras.dynamic.meff*f[i])/dNH; // New infection
                rate_progress_E_to_I1[i] = (sigma*p_BS);  // End latency period (become infectious to tsetse)
                rate_die_naturally_E[i] = mu;  // Die naturally while in E
                rate_progress_I1_to_I2[i] = phi; // Progress to stage 2
                rate_die_naturally_I1[i] = (mu + omega_IB); // Die naturally while in stage 1
                // Seperating gHAT death and passive_I2
                // rate_passive_or_unnatural_death_I2[i] = gamma; // Passive detection or death from stage 2
                rate_passive_I2[i] = gamma * paras.passive.u(time_for_passive_purposes); // Passive detection or death from stage 2
                rate_unnatural_death_I2[i] = gamma * (1 - paras.passive.u(time_for_passive_purposes)); // Passive detection or death from stage 2
                rate_die_naturally_I2[i] = mu; // Die naturally while in stage 2
                rate_die_naturally_R_or_lose_immunity[i] = (omega + mu);  // Die naturally or lose immunity from recovered
                rate_passive_I1[i] = eta; // Passive detection from stage 1
                rate_progress_E_to_IS[i] = sigma * (1-p_BS); // End latency period, become skin infection
                rate_progress_IS_to_I1[i] = theta; // Progress from skin to blood infection
                rate_die_naturally_or_self_cure_IS[i] = (mu + omega_IS); // Die naturally or recover from skin infection

                // And we draw hashed, truncated bernoullis
                events_new_infection[i] = rng.ran_summed_truncated_bernoulli(tau*rate_new_infection[i],state.S_H[i], rng.calculate_hash(int(365*t/tau), Salt, 1));
                events_progress_E_to_I1[i] = rng.ran_summed_truncated_bernoulli(tau*rate_progress_E_to_I1[i],state.E_H[i], rng.calculate_hash(int(365*t/tau), Salt, 2));
                events_die_naturally_E[i] = rng.ran_summed_truncated_bernoulli(tau*rate_die_naturally_E[i],state.E_H[i], rng.calculate_hash(int(365*t/tau), Salt, 3));
                events_progress_I1_to_I2[i] = rng.ran_summed_truncated_bernoulli(tau*rate_progress_I1_to_I2[i],state.I1_H[i], rng.calculate_hash(int(365*t/tau), Salt, 4));
                events_die_naturally_I1[i] = rng.ran_summed_truncated_bernoulli(tau*rate_die_naturally_I1[i],state.I1_H[i], rng.calculate_hash(int(365*t/tau), Salt, 5));
                // Seperating gHAT death and passive_I2
                // events_passive_or_unnatural_death_I2[i] = rng.ran_summed_truncated_bernoulli(tau*rate_passive_or_unnatural_death_I2[i],state.I2_H[i], rng.calculate_hash(int(365*t/tau), Salt, 6));
                events_passive_I2[i] = rng.ran_summed_truncated_bernoulli(tau*rate_passive_I2[i],state.I2_H[i], rng.calculate_hash(int(365*t/tau), Salt, 6));
                events_unnatural_death_I2[i] = rng.ran_summed_truncated_bernoulli(tau*rate_unnatural_death_I2[i],state.I2_H[i], rng.calculate_hash(int(365*t/tau), Salt, 16));
                events_die_naturally_I2[i] = rng.ran_summed_truncated_bernoulli( tau*rate_die_naturally_I2[i],state.I2_H[i], rng.calculate_hash(int(365*t/tau), Salt, 7));
                events_die_naturally_R_or_lose_immunity[i] = rng.ran_summed_truncated_bernoulli(tau*rate_die_naturally_R_or_lose_immunity[i],state.R_H[i], rng.calculate_hash(int(365*t/tau), Salt, 8));
                events_passive_I1[i] = rng.ran_summed_truncated_bernoulli(tau*rate_passive_I1[i],state.I1_H[i], rng.calculate_hash(int(365*t/tau), Salt, 9));
                events_progress_E_to_IS[i] = rng.ran_summed_truncated_bernoulli(tau*rate_progress_E_to_IS[i],state.E_H[i], rng.calculate_hash(int(365*t/tau), Salt, 10));
                events_progress_IS_to_I1[i] = rng.ran_summed_truncated_bernoulli(tau*rate_progress_IS_to_I1[i],state.IS_H[i], rng.calculate_hash(int(365*t/tau), Salt, 11));
                events_die_naturally_or_self_cure_IS[i] = rng.ran_summed_truncated_bernoulli(tau*rate_die_naturally_or_self_cure_IS[i],state.IS_H[i], rng.calculate_hash(int(365*t/tau), Salt, 12));

            }else{
                // Or we use the older non-reproducible Poisson method, where we use compartmental rates
                rate_new_infection[i] = (state.I_V_weighted(model_state.vc_state.getInfectionCoverage(t))*paras.dynamic.alpha*paras.dynamic.meff*f[i]*state.S_H[i])/dNH; // New infection
                rate_progress_E_to_I1[i] = (sigma*p_BS) * state.E_H[i];  // End latency period (become infectious to tsetse)
                rate_die_naturally_E[i] = mu    * state.E_H[i];  // Die naturally while in E
                rate_progress_I1_to_I2[i] = phi   * state.I1_H[i]; // Progress to stage 2
                rate_die_naturally_I1[i] = (mu + omega_IB) * state.I1_H[i]; // Die naturally while in stage 1
                // rate_passive_or_unnatural_death_I2[i] = gamma * state.I2_H[i]; // Passive detection or death from stage 2
                rate_passive_I2[i] = gamma * paras.passive.u(time_for_passive_purposes) * state.I2_H[i]; // Passive detection or death from stage 2
                rate_unnatural_death_I2[i] = gamma * (1 - paras.passive.u(time_for_passive_purposes)) * state.I2_H[i]; // Passive detection or death from stage 2
                rate_die_naturally_I2[i] = mu    * state.I2_H[i]; // Die naturally while in stage 2
                rate_die_naturally_R_or_lose_immunity[i] = (omega + mu) * state.R_H[i];  // Die naturally or lose immunity from recovered
                rate_passive_I1[i] = eta   * state.I1_H[i]; // Passive detection from stage 1
                rate_progress_E_to_IS[i] = sigma * (1-p_BS) * state.E_H[i]; // End latency period, become skin infection
                rate_progress_IS_to_I1[i] = theta * state.IS_H[i]; // Progress from skin to blood infection
                rate_die_naturally_or_self_cure_IS[i] = (mu + omega_IS) * state.IS_H[i]; // Die naturally or recover from skin infection

                // Poissons are drawn for the number of events. We set hash_val=0 so that no random hashing occurs
                events_new_infection[i] = rng.ran_poisson(tau*rate_new_infection[i],0);
                events_progress_E_to_I1[i] = rng.ran_poisson(tau*rate_progress_E_to_I1[i],0);
                events_die_naturally_E[i] = rng.ran_poisson(tau*rate_die_naturally_E[i],0);
                events_progress_I1_to_I2[i] = rng.ran_poisson(tau*rate_progress_I1_to_I2[i],0);
                events_die_naturally_I1[i] = rng.ran_poisson(tau*rate_die_naturally_I1[i],0);
                // events_passive_or_unnatural_death_I2[i] = rng.ran_poisson(tau*rate_passive_or_unnatural_death_I2[i],0);
                events_passive_I2[i] = rng.ran_poisson(tau*rate_passive_I2[i],0);
                events_unnatural_death_I2[i] = rng.ran_poisson(tau*rate_unnatural_death_I2[i],0);
                events_die_naturally_I2[i] = rng.ran_poisson( tau*rate_die_naturally_I2[i],0);
                events_die_naturally_R_or_lose_immunity[i] = rng.ran_poisson(tau*rate_die_naturally_R_or_lose_immunity[i],0);
                events_passive_I1[i] = rng.ran_poisson(tau*rate_passive_I1[i],0);
                events_progress_E_to_IS[i] = rng.ran_poisson(tau*rate_progress_E_to_IS[i],0);
                events_progress_IS_to_I1[i] = rng.ran_poisson(tau*rate_progress_IS_to_I1[i],0);
                events_die_naturally_or_self_cure_IS[i] = rng.ran_poisson(tau*rate_die_naturally_or_self_cure_IS[i],0);

            }
        }

        // #ifdef DEBUG_PRINT
        //     if (t == 1998) {
        //         for (size_t i=0; i <= 3; i += 3) {
        //             model_instance.out_stream << "\nRates for i = " + std::to_string(i) + "\n";
        //             model_instance.out_stream << "NewInfRate " + std::to_string(rate_new_infection[i]) + "/";
        //             model_instance.out_stream << "EtoI1Rate " + std::to_string(rate_progress_E_to_I1[i]) + "/";
        //             model_instance.out_stream << "muERate " + std::to_string(rate_die_naturally_E[i]) + "/";
        //             model_instance.out_stream << "I1toI2Rate " + std::to_string(rate_progress_I1_to_I2[i]) + "/";
        //             model_instance.out_stream << "muI1Rate " + std::to_string(rate_die_naturally_I1[i]) + "/";
        //             model_instance.out_stream << "passiveI2Rate " + std::to_string(rate_passive_or_unnatural_death_I2[i]) + "/";
        //             model_instance.out_stream << "muI2Rate " + std::to_string(rate_die_naturally_I2[i]) + "/";
        //             model_instance.out_stream << "muRRate " + std::to_string(rate_die_naturally_R_or_lose_immunity[i]) + "/";
        //             model_instance.out_stream << "passiveI1Rate " + std::to_string(rate_passive_I1[i]) + "/";
        //             model_instance.out_stream << "EtoISRate " + std::to_string(rate_progress_E_to_IS[i]) + "/";
        //             model_instance.out_stream << "IStoI1Rate " + std::to_string(rate_progress_IS_to_I1[i]) + "/";
        //             model_instance.out_stream << "muISRate " + std::to_string(rate_die_naturally_or_self_cure_IS[i]) + "/";
        //         }
        //         model_instance.out_stream << "\n\n" + std::to_string(tau) + "\n\n";
        //     }
        // #endif

        // ***************************************************
        // * Calculate the number of human and vector events *
        // * - Vectors                                       *
        // ***************************************************

        double infection_coverage = model_state.vc_state.getInfectionCoverage(t);
        
        totalPrev_V_accumulator += infection_coverage * (state.I_V[0] + state.E1_V[0] + state.E2_V[0] + state.E3_V[0]);
        totalPrev_V_accumulator += (1-infection_coverage) * (state.I_V[1] + state.E1_V[1] + state.E2_V[1] + state.E3_V[1]);
        totalPrev_Vsal_accumulator += infection_coverage * state.I_V[0] + (1 - infection_coverage) * state.I_V[1];

        const double K_V = paras.pop.N_H * paras.dynamic.mu_V / (paras.dynamic.xi_V * paras.dynamic.xi_V * paras.dynamic.p_survive * (paras.dynamic.p_survive * paras.dynamic.B_V / paras.dynamic.mu_V - 1));

        double transmission_to_vector = 0;
        for (size_t i = 0; i < num_pop_classes; ++i) {
            double dNH = N_H[i] > 0 ? N_H[i] : 1;
            transmission_to_vector += f[i] * (state.I1_H[i] + state.I2_H[i] + paras.dynamic.x * state.IS_H[i])/dNH;
        }
        transmission_to_vector *= paras.dynamic.p_V;

        const double sig3 = 3 * paras.dynamic.sigma_V;

        // const double N_V_star = paras.pop.N_H;

        // const double S_V_star       = paras.dynamic.mu_V  * N_V_star / (paras.dynamic.alpha + paras.dynamic.mu_V);
        // const double G_V_star_noinf = paras.dynamic.alpha * N_V_star / (paras.dynamic.alpha + paras.dynamic.mu_V);
        // const double P_V_star       = (paras.dynamic.alpha + paras.dynamic.mu_V) * S_V_star / (paras.dynamic.xi_V * paras.dynamic.p_survive);

        // Runge-Kutta method for vectors

        std::array<std::array<double,num_vector_classes>,7> dVector;
        { // New block scope for temporary state variables

            for (size_t i_vec_class = 0; i_vec_class < num_vector_classes; ++i_vec_class) {

                double f_T = 0;
                if (i_vec_class == 0) {
                    f_T = model_state.vc_state.getTargetDie(t, paras.vector);
                }

                std::array<std::array<double,7>,4> rungeKutta_k;

                double S_V  = state.S_V[i_vec_class];
                double E1_V = state.E1_V[i_vec_class];
                double E2_V = state.E2_V[i_vec_class];
                double E3_V = state.E3_V[i_vec_class];
                double I_V  = state.I_V[i_vec_class];
                double G_V  = state.G_V[i_vec_class];
                double P_V  = state.P_V[i_vec_class];
                for (size_t i = 0; i< 4; ++i) {
                    if (i > 0) {
                        double factor = i==3 ? 1 : 0.5;
                        S_V  += rungeKutta_k[i-1][0] * tau * factor;
                        E1_V += rungeKutta_k[i-1][1] * tau * factor;
                        E2_V += rungeKutta_k[i-1][2] * tau * factor;
                        E3_V += rungeKutta_k[i-1][3] * tau * factor;
                        I_V  += rungeKutta_k[i-1][4] * tau * factor;
                        G_V  += rungeKutta_k[i-1][5] * tau * factor;
                        P_V  += rungeKutta_k[i-1][6] * tau * factor;
                    }

                    const double N_V = S_V+E1_V+E2_V+E3_V+I_V+G_V;

                    rungeKutta_k[i] = {
                        paras.dynamic.xi_V * paras.dynamic.p_survive * P_V - (paras.dynamic.alpha + paras.dynamic.mu_V) * S_V, // Teneral
                        paras.dynamic.alpha * transmission_to_vector * (S_V + paras.dynamic.epsilon * G_V) * (1 - f_T) - (sig3 + paras.dynamic.mu_V + paras.dynamic.alpha * f_T) * E1_V, //Exposed
                        sig3 * E1_V - (sig3 + paras.dynamic.mu_V + paras.dynamic.alpha * f_T) * E2_V, // Latencies
                        sig3 * E2_V - (sig3 + paras.dynamic.mu_V + paras.dynamic.alpha * f_T) * E3_V, // Latencies
                        sig3 * E3_V - (paras.dynamic.mu_V + paras.dynamic.alpha * f_T) * I_V, // Infectious
                        paras.dynamic.alpha * S_V * (1 - f_T) * (1 - transmission_to_vector) -
                            paras.dynamic.alpha * G_V * (f_T + (1 - f_T) * paras.dynamic.epsilon * transmission_to_vector) -
                            paras.dynamic.mu_V * G_V, // Non-teneral
                        paras.dynamic.B_V * N_V - (paras.dynamic.xi_V + P_V / K_V) * P_V // Pupa
                    };
                }

                for (size_t i = 0; i < 7; ++i) {
                    dVector[i][i_vec_class] = tau * (rungeKutta_k[0][i] + 2*rungeKutta_k[1][i] + 2*rungeKutta_k[2][i] + rungeKutta_k[3][i]) / 6;
                };
            }
        }

        // **********************************
        // * Apply the effects to the state *
        // * - Humans                       *
        // **********************************

        for (size_t i = 0; i < num_pop_classes; ++i) {
            state.S_H[i]   += -events_new_infection[i] // infection
                            +  events_die_naturally_E[i] // birth (E)
                            +  events_die_naturally_I1[i] // birth (I1)
                            +  events_die_naturally_I2[i] // birth (I2)
                            +  events_die_naturally_R_or_lose_immunity[i] // birth (R)
                            +  events_die_naturally_or_self_cure_IS[i]; // birth (IS)
            state.E_H[i]   +=  events_new_infection[i] // infection
                            -  events_progress_E_to_I1[i] // progression (I1)
                            -  events_die_naturally_E[i] // death
                            -  events_progress_E_to_IS[i]; // progression (IS)
            state.I1_H[i]  +=  events_progress_E_to_I1[i] // progression in (E)
                            -  events_progress_I1_to_I2[i] // progression out
                            -  events_die_naturally_I1[i] // death
                            -  events_passive_I1[i] // passive detection
                            +  events_progress_IS_to_I1[i]; // progression in (IS)
            state.I2_H[i]  +=  events_progress_I1_to_I2[i] // progression in
                            -  events_passive_I2[i] // passive detection
                            -  events_unnatural_death_I2[i] // death from gHAT
                            -  events_die_naturally_I2[i]; // death
            state.R_H[i]   +=  events_passive_I2[i] // passive detection (s2)
                            +  events_unnatural_death_I2[i] // death from gHAT
                            -  events_die_naturally_R_or_lose_immunity[i] // death
                            +  events_passive_I1[i]; // passive detection (s1)
            state.IS_H[i]  +=  events_progress_E_to_IS[i] // progression in
                            -  events_progress_IS_to_I1[i] // progression out
                            -  events_die_naturally_or_self_cure_IS[i]; // death

            // Check nothing is negative

            // Make a hash value to be used for the checking negatives. This is zero when not using reproducible method
            unsigned long hash_val_for_other_events = 0;
            if (reproducible_method){
                hash_val_for_other_events = rng.calculate_hash(int(365*t/tau), Salt, 20);
            }
            if (state.E_H[i] < 0) {
                int const& overflow = -state.E_H[i];
                int& num_death_events  = events_die_naturally_E[i];
                int& num_prog1_events  = events_progress_E_to_I1[i];
                int& num_progS_events  = events_progress_E_to_IS[i];
                int num_death_overflow = rng.ran_hypergeometric(num_death_events, num_prog1_events + num_progS_events, overflow, hash_val_for_other_events);
                int num_prog1_overflow = rng.ran_hypergeometric(num_prog1_events, num_progS_events, overflow - num_death_overflow, hash_val_for_other_events * 2);
                int num_progS_overflow = overflow - num_death_overflow - num_prog1_overflow;
                state.E_H[i]   = 0;
                state.I1_H[i] -= num_prog1_overflow;
                state.IS_H[i] -= num_progS_overflow;
                state.S_H[i]  -= num_death_overflow;
                num_prog1_events -= num_prog1_overflow;
                num_progS_events -= num_progS_overflow;
                num_death_events -= num_death_overflow;
            }
            if (state.IS_H[i] < 0) {
                int const& overflow = -state.IS_H[i];
                int& num_death_events = events_die_naturally_or_self_cure_IS[i];
                int& num_prog_events  = events_progress_IS_to_I1[i];
                int const num_death_overflow = rng.ran_hypergeometric(num_death_events, num_prog_events, overflow, hash_val_for_other_events * 3);
                int const num_prog_overflow  = overflow - num_death_overflow;
                state.IS_H[i]  = 0;
                state.I1_H[i] -= num_prog_overflow;
                state.S_H[i]  -= num_death_overflow;
                num_prog_events -= num_prog_overflow;
                num_death_events -= num_death_overflow;
            }
            if (state.I1_H[i] < 0) {
                int const& overflow = -state.I1_H[i];
                int& num_death_events  = events_die_naturally_I1[i];
                int& num_prog_events   = events_progress_I1_to_I2[i];
                int& num_detect_events = events_passive_I1[i];
                int const  num_death_overflow  = rng.ran_hypergeometric(num_death_events, num_prog_events + num_detect_events, overflow, hash_val_for_other_events * 4);
                int const  num_prog_overflow   = rng.ran_hypergeometric(num_prog_events, num_detect_events, overflow - num_death_overflow, hash_val_for_other_events * 5);
                int const  num_detect_overflow = overflow - num_death_overflow - num_prog_overflow;
                state.I1_H[i]  = 0;
                state.I2_H[i] -= num_prog_overflow;
                state.S_H[i]  -= num_death_overflow;
                state.R_H[i]  -= num_detect_overflow;
                num_prog_events -= num_prog_overflow;
                num_death_events -= num_death_overflow;
                num_detect_events -= num_detect_overflow;
            }
            if (state.I2_H[i] < 0) {
                int const& overflow = -state.I2_H[i];
                int& num_death_events  = events_die_naturally_I2[i];
                int& num_detect_events = events_passive_I2[i];
                // int& num_gHATdeath_events = events_unnatural_death_I2[i];
                // int num_death_overflow  = rng.ran_hypergeometric(num_death_events, num_detect_events, overflow, hash_val_for_other_events * 6);
                // int num_detect_overflow = overflow - num_death_overflow;
                int& num_gHATdeath_events = events_unnatural_death_I2[i];
                int const  num_death_overflow  = rng.ran_hypergeometric(num_death_events, num_gHATdeath_events + num_detect_events, overflow, hash_val_for_other_events * 6);
                int const  num_gHATdeath_overflow   = rng.ran_hypergeometric(num_gHATdeath_events, num_detect_events, overflow - num_death_overflow, hash_val_for_other_events * 16);
                int num_detect_overflow = overflow - num_death_overflow - num_gHATdeath_overflow;

                state.I2_H[i]  = 0;
                // state.R_H[i]  -= num_detect_overflow;
                state.R_H[i]  -= num_detect_overflow + num_gHATdeath_overflow;
                state.S_H[i]  -= num_death_overflow;
                num_death_events -= num_death_overflow;
                num_detect_events -= num_detect_overflow;
                num_gHATdeath_events -= num_gHATdeath_overflow;

                events_passive_I2[i] = num_detect_events;
                events_unnatural_death_I2[i] = num_gHATdeath_events;
            }
            if (state.R_H[i] < 0) {
                int const& num_overflow = -state.R_H[i];
                state.S_H[i] += state.R_H[i];
                state.R_H[i]  = 0;
                events_die_naturally_R_or_lose_immunity[i] -= num_overflow;
            }

            UnsampledCases new_cases(model_state.year);

            if (i < num_pop_classes_screened) {
                if (events_passive_I1[i] > 0) {
                    new_cases.Passive1 += events_passive_I1[i];
                    model_aggregates.event_table.add(CaseEvent(t,i,CaseEvent::InfectionStage::STAGE_1,CaseEvent::DetectionType::PASSIVE,events_passive_I1[i]));
                }
                if (events_passive_I2[i] > 0) {
                    new_cases.Passive2 += events_passive_I2[i];
                    model_aggregates.event_table.add(CaseEvent(t,i,CaseEvent::InfectionStage::STAGE_2,CaseEvent::DetectionType::PASSIVE,events_passive_I2[i]));
                }
                if (events_unnatural_death_I2[i] > 0) {
                    new_cases.Deaths += events_unnatural_death_I2[i];
                    model_aggregates.event_table.add(DeathEvent(t,i,events_unnatural_death_I2[i]));
                }
                if (events_new_infection[i] > 0) {
                    new_cases.NewInfH += events_new_infection[i];
                    model_aggregates.event_table.add(InfectionEvent(t,i,events_new_infection[i]));
                    prevalence.Transmission = true;
                }

                // TODO: Change the loop/if order here

                if (new_cases) {
                    const UnsampledCases secondary_cases = model_instance.case_triggers->executeRecursively(new_cases,model_state,model_aggregates,model_instance.out_stream);
                    // Recalculate the next time in case any triggers have been moved
                    end_time = std::min(end_time,model_instance.time_triggers->getNextTime(t));
                    new_cases += secondary_cases;
                }

                cases += new_cases;

                // We used to use the numbers after the new transmissions/transitions are processed.
                // Now anyone who becomes/stops being infected during a day gets half a day's worth of PersonYrs
                PersonYrs1_accumulator += (state_at_start_of_day.I1_H[i] + state.I1_H[i]) / 2.0 * tau/365; // Tau is in days - hence divided by 365
                PersonYrs2_accumulator += (state_at_start_of_day.I2_H[i] + state.I2_H[i]) / 2.0 * tau/365;
                PersonYrsS_accumulator += (state_at_start_of_day.IS_H[i] + state.IS_H[i]) / 2.0 * tau/365;

                totalPrev_H_accumulator += (state_at_start_of_day.I1_H[i] + state.I1_H[i] + state_at_start_of_day.I2_H[i] + state.I2_H[i]) / 2.0;
                totalPrev_S_accumulator += (state_at_start_of_day.IS_H[i] + state.IS_H[i]) / 2.0;
            } else if (i == num_pop_classes_screened) {
                // Animals are in I1_H[4]
                totalPrev_A_accumulator += (state_at_start_of_day.I1_H[i] + state.I1_H[i]) / 2.0;
                AnimalYrs_accumulator   += (state_at_start_of_day.I1_H[i] + state.I1_H[i]) / 2.0 * tau/365;

                if (events_new_infection[i] > 0) {
                    new_cases.NewInfA += events_new_infection[i];
                    model_aggregates.event_table.add(InfectionEvent(t,i,events_new_infection[i]));
                    prevalence.Transmission = true;
                }
            }
        }

        infection_accumulator += (!state_at_start_of_day.isEliminated() + !state.isEliminated()) / 2.0;

        if (state.isEliminated() && !state_at_start_of_day.isEliminated()) {
            model_aggregates.event_table.add(EliminationEvent(t + tau/(365 * 2),EliminationEvent::Category::BOTH));
        }
        if (state.isEliminated(true,false) && !state_at_start_of_day.isEliminated(true,false)) {
            model_aggregates.event_table.add(EliminationEvent(t + tau/(365 * 2),EliminationEvent::Category::HUMAN));
        }
        if (state.isEliminated(false,true) && !state_at_start_of_day.isEliminated(false,true)) {
            model_aggregates.event_table.add(EliminationEvent(t + tau/(365 * 2),EliminationEvent::Category::ANIMAL));
        }


        // **********************************
        // * Apply the effects to the state *
        // * - Vectors                      *
        // **********************************

        // Compute new vector numbers after time tau
        for (size_t i_vec_class = 0; i_vec_class < num_vector_classes; ++i_vec_class) {
            state.S_V[i_vec_class]  += dVector[0][i_vec_class];
            state.E1_V[i_vec_class] += dVector[1][i_vec_class];
            state.E2_V[i_vec_class] += dVector[2][i_vec_class];
            state.E3_V[i_vec_class] += dVector[3][i_vec_class];
            state.I_V[i_vec_class]  += dVector[4][i_vec_class];
            state.G_V[i_vec_class]  += dVector[5][i_vec_class];
            state.P_V[i_vec_class]  += dVector[6][i_vec_class];
        }

        overrun_time = t - end_time; // + tau/365?
    };

    int N_H_total = N_H[0]+N_H[1]+N_H[2]+N_H[3];

    prevalence.MeanPrevPctH = 100.0 * totalPrev_H_accumulator / N_H_total / num_steps;
    prevalence.MeanPrevPctS = 100.0 * totalPrev_S_accumulator / N_H_total / num_steps;
    prevalence.MeanPrevPctA = 100.0 * totalPrev_A_accumulator / (paras.pop.f_A * N_H_total) / num_steps;
    prevalence.MeanPrevPctV = 100.0 * totalPrev_V_accumulator / N_H_total / num_steps;
    prevalence.MeanPrevPctVsal = 100.0 * totalPrev_Vsal_accumulator / N_H_total / num_steps;

    prevalence.Infection = infection_accumulator / num_steps;

    prevalence.PersonYrs1 = PersonYrs1_accumulator;
    prevalence.PersonYrs2 = PersonYrs2_accumulator;
    prevalence.PersonYrsS = PersonYrsS_accumulator;
    prevalence.AnimalYrs  = AnimalYrs_accumulator;

    model_aggregates.prevalence_table[model_state.year] += prevalence;

    #ifdef DEBUG_PRINT
        model_instance.out_stream << cases.total_cases(true,true) - cases_before << " cases detected during dynamic process (including case triggers)" << "\n";
        model_instance.out_stream << "Total cases this year so far: " << cases.total_cases(true,true) << " of which " << (cases.ActiveFP+cases.ActiveTTFP) << " were false positives.\n";
    #endif
}
