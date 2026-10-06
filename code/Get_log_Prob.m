
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                                       %
%   This code computes the (negative) Log posterior probability for UpdatedParas selected in MCMC                       %
%                                                                                                                       %
%   Inputs:                                                                                                             %
%       Data - structure containing location-specific historical data                                                   %
%       Paras - structure containing location-specific parameters (fixed, fitted and intervention parameters)           %
%       fitted_para_names - cell array containing names of fitted parameters in order they appear in FittedParameters   %
%       UpdatedParas - vector containing values of fitted parameters selected in MCMC                                   %
%       FittedPrior - structure containing prior distributions of fitted parameters                                     %
%       CstrParas - structure containing constrained parameters                                                         %
%       ProjStrat - structure containing parameters associated with future strategy                                     %
%                                                                                                                       %
%   Outputs:                                                                                                            %
%       neg_log_prob - negative log posterior probability                                                               %
%                                                                                                                       %
%   Functions required: GetEndemicEq & ODEHATmodel & log_betabinopdf & log_binopdf & GetScaledScreening                 %
%                                                                                                                       %
%   Note: future strategy is always Strat0 for fitting, which skips forcasting part                                     %
%                                                                                                                       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function neg_log_Prob = Get_log_Prob(Data, Paras, fitted_para_names, UpdatedParas, FittedPrior, CstrParas, ProjStrat)
    neg_log_Prob=0;
    NumFittedParas = length(fitted_para_names);
    NumPriors = length(FittedPrior.PriorList);
    PriorList = FittedPrior.PriorList;
    
    % Replace values of fitted parameters in Paras with proposed values from sampling
    for i = 1 : NumFittedParas
        Paras.(fitted_para_names{i}) = UpdatedParas(i);
    end

    % Check if proposed fitted parameters should be immediately rejected
    for i=1 : NumFittedParas
        if any(strcmp(FittedPrior.(fitted_para_names{i}){2}, {'Beta','Beta_shifted'}))
            if Paras.(fitted_para_names{i})>=FittedPrior.(fitted_para_names{i}){1}(2) || Paras.(fitted_para_names{i})<=FittedPrior.(fitted_para_names{i}){1}(1)%parameters <0
                neg_log_Prob=Inf;
                break
            end
        elseif Paras.(fitted_para_names{i})>FittedPrior.(fitted_para_names{i}){1}(2) || Paras.(fitted_para_names{i})<FittedPrior.(fitted_para_names{i}){1}(1)%parameters <0
            neg_log_Prob=Inf;
            break
        end
    end
    
    % Change the value of constrained parameter and reject if they sit outside of given ranges
    if size(CstrParas, 1) == 1
        k = [Paras.k1 Paras.k2 Paras.k3 Paras.k4];
        Paras.(CstrParas.Notation{:}) = 1 - sum(k(~strcmp(CstrParas.Notation, {'k1','k2','k3','k4'})));
        if Paras.(CstrParas.Notation{:}) > CstrParas.Upper || Paras.(CstrParas.Notation{:}) < CstrParas.Lower
            neg_log_Prob=Inf;
        end
    end


    
    % Update screening info in data
    if Paras.ActiveNeg.Fitting ~= 0
        for i = 1 : Paras.ActiveNeg.Fitting
            Data.ActiveNeg(Paras.ActiveNeg.YearIdx(i)) = Paras.(Paras.ActiveNeg.Notation{i});
        end
        scr = GetScaledScreening(Data.ActivePos+Data.ActiveNeg, Data.ModelYears, Paras.ScreeningBeforeData,...
                                 Paras.ScreeningCapacity, Data.PopGrowth, Data.N_H, Data.PopSizeYear, Paras);
        Data.ModelScreeningTime  = scr.ModelScreeningTime;
        Data.ModelScreeningFreq  = scr.ModelScreeningFreq;
        Data.ModelPeopleScreened = scr.ModelPeopleScreened;
    end
    
    % Other constraints
    Z = max(Data.ModelPeopleScreened) / (Data.N_H * (Paras.k1 + Paras.k2)); %%%%%%%%%% NEED TO CHNAGE IF DOOR-TO-DOOR HAPPENED

    if Paras.k1 + Paras.k2 + Paras.k3 + Paras.k4 ~= 1   ... %population proportions are more than 1
       || Z > 1 ...                             %or screening exceeds the participating population
       || Paras.f_H + Paras.f_A > 1 ...         %or biting on reservoir hosts exceeds total biting minus biting on humans
       || Paras.gamma_H0 < (1 - Paras.u) * Paras.gamma_H ...     %or gamma_H0 cannot explain the number of deaths
       || Paras.gamma_H0 > Paras.gamma_H ...    %or health system got worse around 2000
       || Paras.gamma_H0 < Paras.mu_H ...       %or we get cases hanging around.
       || Paras.specificityMSF > Paras.specificity  % MSF spec > local programme spec
        neg_log_Prob=Inf; 
    end

    
    if neg_log_Prob ~= Inf
	    % Get ICs	
        [meff, ICs] = GetEndemicEq(Data.N_H, Paras); 	
        
        % Run Model from IC	
        Paras.death = (1-Paras.u) * Paras.gamma_H;	
        Paras.effcy = 1;
        
        % add eta_H_pre_rapid and gamma_H_pre_rapid to Paras
        if Paras.d_rapid ~= Inf && ismember('eta_H_amp', fitted_para_names)
            if ismember('d_change', fitted_para_names) % fitted d_change
                Paras.eta_H_pre_rapid = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.eta_H;
                Paras.gamma_H_pre_rapid = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.gamma_H;
            elseif ismember('d_steep', fitted_para_names) % fixed d_change and fitted d_steep (e.g. Kongo Central)
                Paras.eta_H_pre_rapid = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.eta_H;
                Paras.gamma_H_pre_rapid = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.gamma_H;
            else % fixed d_change and d_steep
                Paras.eta_H_pre_rapid = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.eta_H;
                Paras.gamma_H_pre_rapid = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.gamma_H;
            end
        else
            Paras.eta_H_pre_rapid = Paras.eta_H;
            Paras.gamma_H_pre_rapid = Paras.gamma_H;
        end

        % add eta_H_pre_PPS and gamma_H_pre_PPS to Paras
        if Paras.PPSstart ~= 0 && strcmp(Paras.PPSlevel, 'fitted') && ismember('b_eta_H_PPS', fitted_para_names) && ismember('eta_H_amp', fitted_para_names)
            if ismember('d_change', fitted_para_names) % fitted d_change
                Paras.eta_H_pre_PPS = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep .* (Paras.PPSstart - Paras.d_change)))) .* Paras.eta_H;
                Paras.gamma_H_pre_PPS = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep .* (Paras.PPSstart - Paras.d_change)))) .* Paras.gamma_H;
            elseif ismember('d_steep', fitted_para_names) % fixed d_change and fitted d_steep (e.g. Kongo Central)
                Paras.eta_H_pre_PPS = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.eta_H;
                Paras.gamma_H_pre_PPS = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.gamma_H;
            else % fixed d_change and d_steep
                Paras.eta_H_pre_PPS = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.eta_H;
                Paras.gamma_H_pre_PPS = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.gamma_H;
            end
        else
            Paras.eta_H_pre_PPS = Paras.eta_H;
            Paras.gamma_H_pre_PPS = Paras.gamma_H;
        end
    	
        [Classes, Aggregate] = ODEHATmodel(meff, ICs, Data, Paras, ProjStrat);

        % Compute log prob
        % Weights from prior (_negative_ log prior probability)
        for i = 1 : NumPriors
            ParaInfo = FittedPrior.(PriorList{i}); % {[Lower, Upper], Distribution, Parameters}
            if strcmp(ParaInfo{2}, 'Gamma_shifted')
                k = ParaInfo{3}(1);
                theta = ParaInfo{3}(2);
                shift = ParaInfo{1}(1);
                neg_log_Prob_gamma = -(k-1) * log(Paras.(PriorList{i}) - shift) + (Paras.(PriorList{i}) - shift) / theta + k * log(theta) + gammaln(k);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_gamma;
                
            elseif strcmp(ParaInfo{2}, 'Beta')
                a=ParaInfo{3}(1);
                b=ParaInfo{3}(2);
                neg_log_Prob_beta = -(a-1) * log(Paras.(PriorList{i})) - (b-1) * log(1 - Paras.(PriorList{i})) + betaln(a,b);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_beta;
            
            elseif strcmp(ParaInfo{2}, 'Beta_shifted') %shifted and scaled prior (eg for specificity)
                a=ParaInfo{3}(1);
                b=ParaInfo{3}(2);
                lb = ParaInfo{1}(1);
                ub = ParaInfo{1}(2);
                para01 = (Paras.(PriorList{i}) - lb) / (ub - lb);
                neg_log_Prob_beta = -(a-1) * log(para01) - (b-1) * log(1 - para01) + betaln(a,b) - log(ub - lb);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_beta;

            elseif strcmp(ParaInfo{2}, 'Exp_shifted') %shifted exponential prior (eg for R0, starting at 1)
                lambda = ParaInfo{3}(1);
                lb = ParaInfo{1}(1);
                neg_log_Prob_exp =  -log(lambda) + (lambda * (Paras.(PriorList{i}) - lb));
                neg_log_Prob = neg_log_Prob + neg_log_Prob_exp;
                
            elseif strcmp(ParaInfo{2}, 'NegBinomial') %negative binomial prior (eg for number of negative active tests when screening number is absent)
                r = ParaInfo{3}(1);
                p = ParaInfo{3}(2);
                f = Paras.(PriorList{i});
                neg_log_Prob_nbin = -gammaln(r + f) + gammaln(r) + gammaln(f + 1) - (r * log(p)) - (f * log(1 - p));
                neg_log_Prob = neg_log_Prob + neg_log_Prob_nbin;

            elseif strcmp(ParaInfo{2}, 'Geometric') %Geometric prior (eg for number of negative active tests when screening number is absent)                lambda = ParaInfo{3}(1);
                f = Paras.(PriorList{i});
                lambda = ParaInfo{3}(1);
                neg_log_Prob_geom = -f*log(1-lambda)-log(lambda);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_geom;

            elseif strcmp(ParaInfo{2}, 'GMM') % M9 BSU : GMM prior for aymptomatic human infection parameters
                asympParas = zeros(1,FittedPrior.GMMprior.Nvar);
                for j = 1:FittedPrior.GMMprior.Nvar
                    asympParas(j) = Paras.(FittedPrior.GMMprior.ParameterNames{j});
                end
                neg_log_Prob_GMM = Get_NegLogGMMpriorProb(asympParas, FittedPrior.GMMprior);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_GMM;

            elseif strcmp(ParaInfo{2}, 'Dirichlet')
                dp = FittedPrior.DirichletPrior.(PriorList{i});
                dirichParas = zeros(1,dp.nFitted);
                for j = 1:dp.nFitted
                    dirichParas(j) = Paras.(dp.FittedNames{j});
                end
                neg_log_Prob_dirich = sum(gammaln(dp.PriorParameters)) - gammaln(sum(dp.PriorParameters)) - (dp.PriorParameters-1)*log(dirichParas)';
                neg_log_Prob = neg_log_Prob + neg_log_Prob_dirich;
            end
        end

        % augment PeopleScreened with missing values
        peopleScreened = Data.PeopleScreened;
        if Paras.ActiveNeg.Fitting ~= 0
            peopleScreened(Paras.ActiveNeg.YearIdx) = Data.ActivePos(Paras.ActiveNeg.YearIdx) + Data.ActiveNeg(Paras.ActiveNeg.YearIdx);
        end
        % Weight from data
        PassiveD = Data.PassiveD1 + Data.PassiveD2 + Data.PassiveDNa;
        if Paras.Last_year ~= 0
            % Using Last_year as a flag for the MSF active HZ in Isangi
            % in which we assume the stage 1 passive detections are FP
            PassiveD_S1FP = Data.PassiveD2 + Data.PassiveDNa;
        end
        ActiveD =  Data.ActiveD1 + Data.ActiveD2 + Data.ActiveDNa;
        AbsPop = Data.N_H * Data.PopGrowth .^ double(Data.Years - Data.PopSizeYear);
        PassiveProb = (Aggregate.PassiveM1' + Aggregate.PassiveM2') / Data.N_H;
        ActiveProb = (Aggregate.ActiveM1' + Aggregate.ActiveM2'+Aggregate.ActiveMFP') .* Data.PopGrowth .^ double(Data.Years - Data.PopSizeYear) ./ peopleScreened;
        PassiveS1Prob = Aggregate.PassiveM1' ./ (Aggregate.PassiveM1' + Aggregate.PassiveM2');
        %ActiveS1Prob = Aggregate.ActiveM1' ./ (Aggregate.ActiveM1' + Aggregate.ActiveM2');

        % Probability that any case is a true positive, assuming FP cannot
        % test positive for parasitology.
        ProbTP = (Aggregate.ActiveM1' + Aggregate.ActiveM2') ...
                   ./ (Aggregate.ActiveM1' + Aggregate.ActiveM2'+Aggregate.ActiveMFP');
        % Paras.ProbPpos is stored in the FixedParameters table of the
        % Paras file. It is:
        %    phi_p / (phi_p + phi_s - phi_p*phi_s)
        % where phi_p is the sensitivty of mAECT conditional on being
        % serologically positive and phi_s is the sensitivity of CATT 1:16
        % conditional on being CATT-wb positive.
        ProbPposGivenSpos = ProbTP * Paras.ProbPpos;
        
        %Tweek for FP
        ProbS1givenTP = Aggregate.ActiveM1' ./ (Aggregate.ActiveM1' + Aggregate.ActiveM2');
        ProbS1givenFP = Paras.S1givenFP;
        ProbTP = (Aggregate.ActiveM1' + Aggregate.ActiveM2') ./ (Aggregate.ActiveM1' + Aggregate.ActiveM2' + Aggregate.ActiveMFP');
        ProbTP(ProbTP < 10^(-5)) = 0;
        
        ActiveS1Prob = ProbS1givenTP.*ProbTP + ProbS1givenFP.*(1-ProbTP);
        % Get AS over-dispersion on an annualised rho (intraclass correlation) basis
        Disp_act = Paras.get_rho_act(Paras, peopleScreened);  %(Paras.kappa_act-1) ./ (peopleScreened-1);
        % and allow for different over-dispersion in AS FP (Tweek for FP in overdispersion)
        Disp_act = Disp_act.*ProbTP ; %need to discuss disp_act is currenlty 1e-3; 
        % Get PS over-dispersion on an annualised rho (intraclass correlation) basis
        Disp_pass = Paras.get_rho_pass(Paras, AbsPop); %(Paras.kappa_pass-1) ./ (AbsPop-1);
        
        firstscreening = find([peopleScreened 1] >= 20, 1); % changed from ~= 0, taking 20 as cut-off for "real" screening
        firstactive = find([ActiveD 1] ~= 0, 1); 
        firstpassive = find([PassiveD 1] ~= 0, 1);

        if ~(any(isinf(Disp_act))||any(Disp_act > 1))  %~any(isinf(Disp_act))  
            for y = min([firstscreening, firstactive, firstpassive]) : length(Data.Years)
                % Passive               
                if Paras.Last_year ~= 0
                    passive_ll = log_betabinopdf(PassiveD_S1FP(y), AbsPop(y), PassiveProb(y), Disp_pass(y)); 
                else
                    passive_ll = log_betabinopdf(PassiveD(y), AbsPop(y), PassiveProb(y), Disp_pass(y))... 
                               + log_binopdf(Data.PassiveD1(y), Data.PassiveD1(y) + Data.PassiveD2(y), PassiveS1Prob(y));
                end
    
                % Active
                try
                    active_ll = log_betabinopdf(ActiveD(y), peopleScreened(y), ActiveProb(y), Disp_act(y)) ...
                              + log_binopdf(Data.ActiveD1(y), Data.ActiveD1(y) + Data.ActiveD2(y), ActiveS1Prob(y)) ...
                              + log_binopdf(Data.ActiveDP(y), Data.ActiveDP(y) + Data.ActiveDS(y), ProbPposGivenSpos(y));
                catch ME
                    err_fn = ['ERROR_in_active_ll_', char(datetime,'yyyyMMdd_HH-mm-ss'), '.mat'];
                    save(err_fn, 'ActiveD', 'peopleScreened', 'ActiveProb', 'Disp_act',...
                                 'Data', 'y', 'Paras', 'ActiveS1Prob');
                    fprintf('\nAS likelihood variables written to:\n  %s\nin the code directory.\n\n', err_fn)
                    rethrow(ME)
                end
    
                neg_log_Prob = neg_log_Prob - active_ll - passive_ll;
                %disp([y,neg_log_Prob,active_ll,passive_ll])
                %disp(ActiveD(y)); disp(peopleScreened(y)); disp(ActiveProb(y)); disp(Disp_act(y))
                %disp(Data.ActiveD1(y)); disp(Data.ActiveD1(y)+Data.ActiveD2(y)); disp(ActiveS1Prob(y));            
                
            end
            % if neg_log_Prob < 0
            %     errfile = ['Get_log_Prob_input-dt',char(datetime,'yyyyMMdd_HHmm_ssSSS'),'.mat'];
            %     save(errfile,'neg_log_Prob','Data', 'Paras', 'fitted_para_names', 'UpdatedParas', 'FittedPrior', 'CstrParas', 'ProjStrat');
            %     error(['Get_log_Prob: neg_log_Prob < 0. See ',errfile])
            % end    
        else % infinite values in Disp_act (happens if number screened is 1)
            neg_log_Prob = Inf;
        end
    
    end
