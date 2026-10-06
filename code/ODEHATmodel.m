
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                               %
%   This code solves ordinary differential equations of the Warwick HAT model                                   %
%                                                                                                               %
%   Inputs:                                                                                                     %
%       meff - number denoting effective vector density, calculated by the relation Paras.R0^2 ~ meff           %
%       ICs - cell array containing endemic equilibrium of given set of parameters                              %
%       Data - structure containing location-specific historical data                                           %
%       Paras - structure containing location-specific parameters (fixed, fitted and intervention parameters)   %
%       ProjStrat - structure containing parameters associated with future strategy                             %
%                                                                                                               %
%   Outputs:                                                                                                    %
%       Classes - table containing time series of model outputs (e.g. susceptible humans, infectious vectors)   %
%       Aggregate - table containing yearly aggregated outputs (e.g. active/passive stage 1/2 cases, deathss)   %
%                                                                                                               %
%   Note: hosts are (1) low-risk, random participants                                                           %
%                   (2) high-risk, random participants                                                          %
%                   (3) low-risk, non-participants                                                              %
%                   (4) high-risk, non-participants                                                             %
%                   (5) reservoir animals                                                                       %
%                   (6) non-reservoir animals, no dynamics and is ignored                                       %
%                                                                                                               %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Classes, Aggregate] = ODEHATmodel(meff, ICs, Data, Paras, ProjStrat)
    ODEoptions = odeset('NonNegative', 1:37); % M9
    [S_H, E_H, IS_H, I1_H, I2_H, R_H, S_A, E_A, I_A, P_V, S_V, G_V, E1_V, E2_V, E3_V, I_V, area_coverage] = ICs{:}; % M9
    
    %k4 = 1 - Paras.k1 - Paras.k2 - Paras.k3;
    N_A = Data.N_H * Paras.k_A;
    % K_V = Data.N_H * Paras.k_V;
    K_V = Data.N_H * Paras.mu_V / (Paras.xi_V^2 * Paras.p_survive * (Paras.p_survive * Paras.B_V / Paras.mu_V - 1));
    
    k=[Paras.k1 Paras.k2 Paras.k3 Paras.k4 Paras.k_A 1];
    s_A=Paras.f_A*((Paras.k1+Paras.k3)+Paras.r*(Paras.k2+Paras.k4))*(1+(1-Paras.f_A-Paras.f_H)/(Paras.f_A+Paras.f_H))/(Paras.k_A*(1-Paras.f_A)*(1-Paras.f_A*(1-Paras.f_A-Paras.f_H)/((1-Paras.f_A)*(Paras.f_A+Paras.f_H))));
    s_N=(1-Paras.f_A-Paras.f_H)*((Paras.k1+Paras.k3)+Paras.r*(Paras.k2+Paras.k4)+Paras.k_A*s_A)/(Paras.f_A+Paras.f_H);
    bitepref=[1 Paras.r 1 Paras.r s_A s_N];            %biting preference on hosts (given no animal reservoir)  
    f=(bitepref.*k)/sum(bitepref.*k);
    f(6)=[];
    bitepref(6)=[];

    if Paras.reinvasion == 1 && Paras.reinvasion_year > Data.ModelScreeningTime(1) && Paras.reinvasion_year < Data.ModelScreeningTime(end) + Data.ModelScreeningFreq(end)/365
        if any(Data.ModelScreeningTime == Paras.reinvasion_year)
            reinvasion = zeros(size(Data.ModelScreeningYear));
            reinvasion(Data.ModelScreeningTime == Paras.reinvasion_year) = Paras.reinvasion_size;
        else
            left_idx = Data.ModelScreeningTime < Paras.reinvasion_year;
            right_idx = Data.ModelScreeningTime > Paras.reinvasion_year;

            AdjustedModelScreeningTime = [Data.ModelScreeningTime(left_idx) Paras.reinvasion_year Data.ModelScreeningTime(right_idx)];
            AdjustedModelPeopleScreened = [Data.ModelPeopleScreened(left_idx) 0 Data.ModelPeopleScreened(right_idx)];
            reinvasion = [zeros(1,nnz(left_idx)) Paras.reinvasion_size zeros(1,nnz(right_idx))];
            AdjustedModelScreeningFreq = 365 * ([AdjustedModelScreeningTime(2:end) AdjustedModelScreeningTime(end)+1] - AdjustedModelScreeningTime);
        end
    else
        AdjustedModelScreeningTime = Data.ModelScreeningTime;
        AdjustedModelPeopleScreened = Data.ModelPeopleScreened;
        AdjustedModelScreeningFreq = Data.ModelScreeningFreq;
        reinvasion = zeros(size(AdjustedModelScreeningTime));
    end
    
    NumberScreening = length(AdjustedModelScreeningTime);

    % Active screening: will move random participating Infectious (I1_H and I2_H) to Recovery at the end of the year
    % Default AS strategy 'traditional' (screen Paras.k1 and Paras.k2 only)
    Nparticipant = Data.N_H * (Paras.k1 + Paras.k2);
    TurnOut1 = AdjustedModelPeopleScreened / Nparticipant;
    TurnOut2 = TurnOut1; % same turn out rate as Paras.k1
    TurnOut3 = zeros(1, NumberScreening); % non-participating
    TurnOut4 = TurnOut3; % non-participating
    
    % Change AS strategy
    % In fitted period (switch to equal screening)
    if isfield(Paras, 'EqualASstart')
        if Paras.EqualASstart ~= 0
            Y = find(AdjustedModelScreeningTime >= Paras.EqualASstart & AdjustedModelScreeningTime < Paras.EqualASend);
            TurnOut1(Y) = AdjustedModelPeopleScreened(Y) / Data.N_H;
            TurnOut2(Y) = TurnOut1(Y);
            TurnOut3(Y) = TurnOut1(Y);
            TurnOut4(Y) = TurnOut1(Y);
        end
    end
    % In projection period (always start with traditional screening)
    mode = split(ProjStrat.NewASstrat, '_');
    M = find(~strcmp(mode, 'traditional')' & ProjStrat.NewASyear <= Data.Years(end));
    if ~isempty(M) % NewASstrat has something other than 'traditional' and simulation uses new screening mode
        NewASyear = [ProjStrat.NewASyear Data.Years(end) + 1];
        for m = M
            Y = find(AdjustedModelScreeningTime >= NewASyear(m) & AdjustedModelScreeningTime < NewASyear(m + 1));
            switch mode{m}
                case 'equal' % door-to-door (all populations get equal probability to be screened)
                    TurnOut1(Y) = AdjustedModelPeopleScreened(Y) / Data.N_H;
                    TurnOut2(Y) = TurnOut1(Y);
                    TurnOut3(Y) = TurnOut1(Y);
                    TurnOut4(Y) = TurnOut1(Y);
                case 'high' % work place screening (k2 group gets screened first and then k4 then k1)
                    TurnOut4(Y) = 0;
                    TurnOut2(Y) = min(AdjustedModelPeopleScreened(Y) / Data.N_H / Paras.k2, 1);
                    if TurnOut2(Y) == 1
                        TurnOut4(Y) = min((AdjustedModelPeopleScreened(Y) / Data.N_H / - Paras.k2) / Paras.k4, 1);
                    end
                    TurnOut1(Y) = max((AdjustedModelPeopleScreened(Y) / Data.N_H - Paras.k2 - Paras.k4) / Paras.k1, 0);
                case 'improved' % non-participating humans are half likely to attend AS than participating humans % ImprovedAS
                    TurnOut4(Y) = 0.5 * AdjustedModelPeopleScreened(Y) / Data.N_H / (Paras.k1 + Paras.k2 + 0.5 * Paras.k3 + 0.5 * Paras.k4);
                    TurnOut1(Y) = 2 * TurnOut4(Y);
                    TurnOut2(Y) = TurnOut1(Y);
                    TurnOut3(Y) = TurnOut4(Y);

            end
        end
    end
    
    TurnOut = [TurnOut1; TurnOut2; TurnOut3; TurnOut4];

    % Specificity by screening
    ScreeningSpecificity = repmat(Paras.specificity, 1, NumberScreening);
    % Lower specificity can exist in some years (eg MSF interventions in
    % Ango and Ganga HZ of Orientale former province).
    altSpec = find(AdjustedModelScreeningTime <= Paras.Last_year);
    ScreeningSpecificity(altSpec) = Paras.specificityMSF; %ScreeningSpecificity(altSpec) * Paras.b_specificity;
    
    % Switch to perfect specificity
    if Paras.year_spec_100pct ~= 0
        ScreeningSpecificity(AdjustedModelScreeningTime >= Paras.year_spec_100pct) = 1;
    end % Spec100

    % Also change sensitivity
    ScreeningSensitivity = repmat(Paras.Sensitivity, 1, NumberScreening);
    ScreeningSensitivity(altSpec) = Paras.SensitivityMSF;
    

    S = NumberScreening + 1;

    if ProjStrat.STyear ~= 0 && AdjustedModelScreeningTime(end) >= ProjStrat.STyear
        S = find(AdjustedModelScreeningTime >= ProjStrat.STyear, 1);
        ScreeningSensitivity(S : end) = Data.PropRDT * ProjStrat.SensRDT + (1 - Data.PropRDT) * ProjStrat.SensCATT;
        ScreeningSpecificity(S : end) = Data.PropRDT * ProjStrat.SpecRDT + (1 - Data.PropRDT) * ProjStrat.SpecCATT;
        if contains(ProjStrat.LabTest, 'N')
            ProjStrat.SensLab = 1;
            ProjStrat.SpecLab = 0;
        end
    end
    
    % Passive screening: move Infected (I1 and I2) to Recovery continuously
    ModelDays = floor(AdjustedModelScreeningTime(1)) * 365 : (floor(AdjustedModelScreeningTime(end)) + 1) * 365; % DailyPS
    if AdjustedModelScreeningTime(1) <= ProjStrat.STyear && ProjStrat.STyear <= AdjustedModelScreeningTime(end) % PassiveST
        D = find(ModelDays == ProjStrat.STyear * 365); % DailyPS
        %eta_H_ST = Paras.eta_H * (1 + Paras.eta_H_amp) * (1 + ProjStrat.STincrease); % PassiveST
        %gamma_H_ST = (Paras.gamma_H * (1 + Paras.gamma_H_amp) - Paras.death) * (1 + ProjStrat.STincrease) + Paras.death; % PassiveST
        eta_H_ST = (Paras.eta_H_pre_rapid / Paras.b_eta_H) * (1 + ProjStrat.STincrease); % PassiveST
        gamma_H_ST = ((Paras.gamma_H_pre_rapid / Paras.b_gamma_H) - Paras.death) * (1 + ProjStrat.STincrease) + Paras.death; % PassiveST
    else
        D = length(ModelDays) + 1; % DailyPS
        eta_H_ST = 0; % PassiveST
        gamma_H_ST = 0; % PassiveST
    end

    if AdjustedModelScreeningTime(1) <= Paras.d_rapid && Paras.d_rapid <= AdjustedModelScreeningTime(end)
        D_rapid = find(ModelDays == ceil(Paras.d_rapid * 365)); % d_rapid is normally at the middle of year
    else
        D_rapid = length(ModelDays) + 1;
    end
    dailyeta_H = [(1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (double(ModelDays(1:D_rapid-1)/365) - (Paras.d_change+Paras.eta_H_lag))))) * Paras.eta_H,...
                   Paras.eta_H_pre_rapid / Paras.b_eta_H * ones(1, length(ModelDays(D_rapid : D-1))),...
                   eta_H_ST * ones(1, length(ModelDays(D : end)))];  % PassiveST % DailyPS
    dailygamma_H = [(1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (double(ModelDays(1:D_rapid-1)/365) - Paras.d_change)))) * Paras.gamma_H,...
                     Paras.gamma_H_pre_rapid / Paras.b_gamma_H * ones(1, length(ModelDays(D_rapid : D-1))),...
                     gamma_H_ST * ones(1, length(ModelDays(D : end)))];  % PassiveST % DailyPS

    % Update passive interruptions
    if strcmp(Paras.PPSlevel, 'PostCATT')
        dailyeta_H(ModelDays >= Paras.PPSstart * 365 & ModelDays < Paras.PPSend * 365) = Paras.eta_H; % DailyPS
        dailygamma_H(ModelDays >= Paras.PPSstart * 365 & ModelDays < Paras.PPSend * 365) = Paras.gamma_H; % DailyPS
    elseif strcmp(Paras.PPSlevel, 'PreCATT') 
        dailyeta_H(ModelDays >= Paras.PPSstart * 365 & ModelDays < Paras.PPSend * 365) = 0; % DailyPS
        dailygamma_H(ModelDays >= Paras.PPSstart * 365 & ModelDays < Paras.PPSend * 365) = Paras.gamma_H0; % DailyPS
    elseif strcmp(Paras.PPSlevel, 'fitted')
        dailyeta_H(ModelDays >= Paras.PPSstart * 365 & ModelDays < Paras.PPSend * 365) = Paras.b_eta_H_PPS * Paras.eta_H_pre_PPS;
        dailygamma_H(ModelDays >= Paras.PPSstart * 365 & ModelDays < Paras.PPSend * 365) = Paras.b_gamma_H_PPS * (Paras.gamma_H_pre_PPS - Paras.death) + Paras.death;
    else
        error("Unrecognised value for PPSlevel. Value should be PreCATT or PostCATT")
    end

    dailyeta_H(ModelDays >= Paras.NoPSstart * 365 & ModelDays < Paras.NoPSend * 365) = 0; % DailyPS
    dailygamma_H(ModelDays >= Paras.NoPSstart * 365 & ModelDays < Paras.NoPSend * 365) = Paras.death; % DailyPS
  
    dailyS2treatment = (dailygamma_H - Paras.death) * Paras.effcy; % DailyPS
    %%is this line needed? No, if we don't want to consider Paras.effcy
    dailygamma_H = Paras.death + dailyS2treatment; % DailyPS
    
    eta_next = dailyeta_H(366: 365: end); % DailyPS
    S2treatment_next = dailyS2treatment(366: 365: end); % DailyPS
    ModelDays = reshape(ModelDays(1:end-1), 365, []); % DailyPS
    dailyeta_H = reshape(dailyeta_H(1:end-1), 365, [])'; % DailyPS
    dailygamma_H = reshape(dailygamma_H(1:end-1), 365, [])'; % DailyPS
    dailyS2treatment = reshape(dailyS2treatment(1:end-1), 365, [])'; % DailyPS

    
    Paras.DeploymentTimesCombined = [Paras.DeploymentTimes ProjStrat.DeploymentTimes];
    Paras.DeploymentAreaCoveragesCombined = [Paras.DeploymentAreaCoverages ProjStrat.DeploymentAreaCoverages];
    Paras.DeploymentInfectionCoveragesCombined = [Paras.DeploymentInfectionCoverages ProjStrat.DeploymentInfectionCoverages];
    Paras.DeploymentTargetDiesCombined = [Paras.TotalTargetDies ProjStrat.TotalTargetDies];
    
    Pop = [S_H S_A E_H E_A IS_H 0 I1_H I_A I2_H 0 R_H 0 P_V S_V G_V E1_V E2_V E3_V I_V area_coverage]; % M9
    T = mod(AdjustedModelScreeningTime(1), 1) * 365;
    
%     Time = AdjustedModelScreeningTime - 2000;
%     Freq = AdjustedModelScreeningFreq;
%     Number = AdjustedModelPeopleScreened;
%     Time
%     Freq
%     Number
    
    AdjustedModelScreeningTime = [AdjustedModelScreeningTime floor(AdjustedModelScreeningTime(end))+1];
    [ActiveMS, ActiveM1, ActiveM2, ActiveMFP, PassiveM1, PassiveM2, DeathsM, PersonYrsMS, PersonYrsM1, PersonYrsM2, AnimalYrsM, MeanPrevPctMH, MeanPrevPctMS, MeanPrevPctMA, MeanPrevPctMV, MeanPrevPctMVsal, NewInfHM, NewInfAM, PerfectSpec, Transmission, Infection, RDTMS, RDTM1, RDTM2, RDTMFP] = deal(zeros(1, length(Data.Years)));
    [ActiveS, Active1, Active2, ActiveFP, Passive1, Passive2, Deaths, PersonYrsS, PersonYrs1, PersonYrs2, AnimalYrs, MeanPrevPctH, MeanPrevPctS, MeanPrevPctA, MeanPrevPctV, MeanPrevPctVsal, NewInfH, NewInfA, Spec, Trans, Inf, RDTS, RDT1, RDT2, RDTFP] = deal(zeros(1, NumberScreening));
%    mod(AdjustedModelScreeningTime(1), 1) * 365 + [sum(AdjustedModelScreeningFreq(1 : 0)) sum(AdjustedModelScreeningFreq(1 : 1))]
%    Y = length(Data.Years);
    Y = length(Data.Years); %%%%%%%%%% ProjStrat
    for s = 1 : NumberScreening
%         s
%         disp(['From ', num2str(AdjustedModelScreeningTime(s)), ' to ', num2str(AdjustedModelScreeningTime(s+1))])
        % No transmissons after EOT

        Trans(s) = nan;
        Inf(s) = nan; % Currently the deterministic model doesn't estimate EoI
        
        % Expected active screening detections (S1/S2) each time interval
        TruePos = TurnOut(:,s) * ScreeningSensitivity(s);
        FalsePos = TurnOut(:,s) * (1 - ScreeningSpecificity(s));
        
%         % If there are less than 0.5 cases per 10,000 above the expect false+ves and if it is before 2018	
%         % Or beyond year_spec_100pct
%         if (ProjStrat.STyear == 0 || AdjustedModelScreeningTime(s) < ProjStrat.STyear) && ...
%             ScreeningSpecificity(s) ~= 1 && AdjustedModelPeopleScreened(s) > 0 && ...
%                (Paras.year_spec_100pct ~= 0 && AdjustedModelScreeningTime(s) >= Paras.year_spec_100pct)
%             ScreeningSpecificity(s : S-1) = 1;
%             FalsePos = TurnOut(:,s) * (1 - ScreeningSpecificity(s));
%         end
         
        
         % Update case numbers from lab test
        if s < S
            ActiveS(s) = 0; %IS_H(end,:) * TruePos * ProjStrat.RelativeSensLabAsymp; % M9
            Active1(s) = I1_H(end,:) * TruePos;
            Active2(s) = I2_H(end,:) * TruePos;
            ActiveFP(s) = S_H(end,:) * FalsePos;
        else
            RDTS(s) = IS_H(end,:) * TruePos;
            RDT1(s) = I1_H(end,:) * TruePos;
            RDT2(s) = I2_H(end,:) * TruePos;
            RDTFP(s) = S_H(end,:) * FalsePos;
            ActiveS(s) = RDTS(s) * ProjStrat.SensLab * ProjStrat.RelativeSensLabAsymp; % M9
            Active1(s) = RDT1(s) * ProjStrat.SensLab;
            Active2(s) = RDT2(s) * ProjStrat.SensLab;
            ActiveFP(s) = RDTFP(s) * (1 - ProjStrat.SpecLab);
            ScreeningSpecificity(s) = ScreeningSpecificity(s) + (1 - ScreeningSpecificity(s)) * ProjStrat.SpecLab;
        end
        Spec(s) = ScreeningSpecificity(s) == 1;
%         Spec(s) = ScreeningSpecificity(s) == 1;
%          %changed FP code here!
%         Active1(s) = I1_H(end,:) * TruePos; %+ 0.5*S_H(end,:) * FalsePos;
%         Active2(s) = I2_H(end,:) * TruePos;%+ 0.5*S_H(end,:) * FalsePos; %assume false positives are detected as 50:50 S2 and S1
%         ActiveFP(s)= S_H(end,:) * FalsePos;
        
        
        % Dynamics
        DandT = TurnOut(:,s)' * ScreeningSensitivity(s) * Paras.Compliance; % proportional change in different HUMAN group
        DandT_S = DandT * (s >= S);  % M9
        ICs = [S_H(end,:) Pop(end,5) E_H(end,:) Pop(end,10) IS_H(end,:).*(1 - DandT_S) Pop(end,15) I1_H(end,:).*(1-DandT) Pop(end,20) I2_H(end,:).*(1-DandT) Pop(end,25) R_H(end,:)+(E_H(end,:)+I1_H(end,:)+I2_H(end,:)).* DandT Pop(end,30:end)]; % M9
        
        %TODO FIX reintroduction
        if reinvasion(s)
            %Tsetse reintroduction due to reinvasion event
            ICs(33) = ICs(33) + reinvasion(s) * Data.N_H * Paras.mu_V / (Paras.mu_V + Paras.alpha0);
            ICs(35) = ICs(35) + reinvasion(s) * Data.N_H * Paras.alpha0 / (Paras.mu_V + Paras.alpha0);
        end
        
        parameter = Paras;
        parameter.f = f';
        parameter.meff = meff;
        parameter.mu_H = [Paras.mu_H*ones(1,4) Paras.mu_A]';
        parameter.sigma_H = [Paras.sigma_H*ones(1,4) Paras.sigma_A]';
        parameter.phi_H = [Paras.phi_H*ones(1,4) Paras.phi_A]';
        parameter.omega_H = [Paras.omega_H*ones(1,4) Paras.omega_A]';
        parameter.K_V = K_V;
        
        % eta and gamme in simulation range
        row = floor(AdjustedModelScreeningTime(s)) - AdjustedModelScreeningTime(1) + 1; % assuming AdjustedModelScreeningTime(1) is an integer (true for deterministic code) % DailyPS
        gamma = dailygamma_H(row, :); % DailyPS
        eta = dailyeta_H(row, :); % DailyPS
        parameter.dailygamma_H = [gamma .* ones(4, 1); Paras.gamma_A * ones(1, length(gamma))]; % DailyPS
        parameter.dailyeta_H = [eta .* ones(4, 1); Paras.eta_A * ones(1, length(eta))]; % DailyPS
        parameter.VC_steep = 25/365; %In days^-1
        parameter.VC_change = 0.35*365; %In days

        %Read in fitted VC info if it exists
        start_t = mod(AdjustedModelScreeningTime(1), 1) * 365;
        parameter.DeploymentTimesDays = 365*(Paras.DeploymentTimesCombined - AdjustedModelScreeningTime(1)) + start_t;

        break_times = ([Paras.DeploymentTimesCombined(Paras.DeploymentTimesCombined > AdjustedModelScreeningTime(s) & Paras.DeploymentTimesCombined < AdjustedModelScreeningTime(s+1)), AdjustedModelScreeningTime(s+1)] - AdjustedModelScreeningTime(1)) * 365 + start_t;
        current_time = (AdjustedModelScreeningTime(s) - AdjustedModelScreeningTime(1)) * 365 + start_t;

        for break_time = break_times

            % Check the area coverage, and if any fly state needs to be changed.
            old_area_coverage = ICs(45);

            index_latest_deployment = find(Paras.DeploymentTimesCombined<=(current_time-start_t)/365 + AdjustedModelScreeningTime(1),1,'last');
            if ~isempty(index_latest_deployment)
                new_infection_coverage = Paras.DeploymentInfectionCoveragesCombined(index_latest_deployment);
                new_area_coverage = Paras.DeploymentAreaCoveragesCombined(index_latest_deployment);

                if new_area_coverage > old_area_coverage
                    % For each fly class
                    for index_covered = 31:2:43
                        index_uncovered = index_covered + 1;
                        % Set the covered population to include some of the flies from the uncovered population (with appropriate weights)
                        ICs(index_covered) = (old_area_coverage * ICs(index_covered) + (new_area_coverage - old_area_coverage) * ICs(index_uncovered))/new_area_coverage;
                    end
                    ICs(45) = new_area_coverage;
                    ICs(46) = 1 - new_area_coverage;
                end
                if new_area_coverage < old_area_coverage
                    for index_covered = 31:2:43
                        index_uncovered = index_covered + 1;
                        % Set the uncovered population to include some of the flies from the covered population (with appropriate weights)
                        ICs(index_uncovered) = ((1 - old_area_coverage) * ICs(index_uncovered) + (old_area_coverage - new_area_coverage) * ICs(index_covered))/(1 - new_area_coverage);
                    end
                    ICs(45) = new_area_coverage;
                    ICs(46) = 1 - new_area_coverage;
                end
            else
                new_infection_coverage = 0;
            end

            time_range = ceil(current_time) : 1 : floor(break_time);

            if mod(current_time,1) ~= 0
                time_range = [current_time, time_range];
            end
            if mod(break_time,1) ~= 0
                time_range = [time_range, break_time];
            end

            [t, pop] = ode45(@diffHATmodel, time_range, ICs, ODEoptions, parameter); % DailyPS

            S_H = pop(:, 1:4);
            S_A = pop(:, 5);
            E_H = pop(:, 6:9);
            E_A = pop(:, 10);
            IS_H = pop(:, 11:14); % M9
            I1_H = pop(:, 16:19);
            I_A = pop(:, 20);
            I2_H = pop(:, 21:24);
            R_H = pop(:, 26:29);
            I_V = pop(:, 43:44);
            E1_V = pop(:, 37:38);
            E2_V = pop(:, 39:40);
            E3_V = pop(:, 41:42);
            N_V = [sum(pop(:, 31:2:43),2) sum(pop(:, 32:2:44),2)];
            infection_coverage = [new_infection_coverage; 1-new_infection_coverage];
            dNH = S_H + E_H + IS_H + I1_H + I2_H + R_H;
            dNH(dNH == 0) = 1;
            dNA = S_A + E_A + I_A;
            dNA(dNA == 0) = 1;
                    
            % Person years infected in S1 and S2 %% 365 what if multiple
            % screening per year
            PersonYrsS(s) = PersonYrsS(s) + trapz(t, sum(IS_H,2)) / 365; % M9
            PersonYrs1(s) = PersonYrs1(s) + trapz(t, sum(I1_H,2)) / 365;
            PersonYrs2(s) = PersonYrs2(s) + trapz(t, sum(I2_H,2)) / 365;
            AnimalYrs(s)  = AnimalYrs(s) + trapz(t, I_A) / 365;
            MeanPrevPctV(s) = MeanPrevPctV(s) + trapz(t, ((I_V + E1_V + E2_V + E3_V) ./ N_V)*infection_coverage) / 365 * 100;
            MeanPrevPctVsal(s) = MeanPrevPctVsal(s) + trapz(t, (I_V ./ N_V)*infection_coverage) / 365 * 100;

            % Passive detections (S1/S2) each time interval
            eta = [eta eta_next(row)]; % DailyPS
            S2treatment = [dailyS2treatment(row, :) S2treatment_next(row)]; % DailyPS
            Passive1(s) = Passive1(s) + trapz(t, eta(mod(floor(t), 366) + 1)'.* sum(I1_H, 2)); % DailyPS
            Passive2(s) = Passive2(s) + trapz(t, S2treatment(mod(floor(t), 366) + 1)'.* sum(I2_H, 2)); % DailyPS

            % Deaths
            Deaths(s) = Deaths(s) + Paras.death * PersonYrs2(s) * 365;

            % New infections (influx into I_1H) %%all human combined???
            FOI_H = Paras.alpha * meff * f(1:4) .* S_H./dNH .* (I_V*infection_coverage);
            FOI_A = Paras.alpha * meff *  f(5) .* S_A./dNA .* (I_V*infection_coverage);

            NewInfH(s) = NewInfH(s) + sum(trapz(t, FOI_H));
            NewInfA(s) = NewInfA(s) + trapz(t, FOI_A);

            Pop = [Pop; pop];
            T = [T; t];

            current_time = break_time;
            ICs = Pop(end,:);
        end
        MeanPrevPctH(s) = (PersonYrs1(s) + PersonYrs2(s)) * 100 / sum(dNH(1,:));
        MeanPrevPctS(s) = PersonYrsS(s) * 100 / sum(dNH(1,:));
        MeanPrevPctA(s) = AnimalYrs(s) * 100 / dNA(1);
        
    end
    
% Output
    % All timepoints
    Classes = array2table([floor(AdjustedModelScreeningTime(1))+T/365 Pop],... 
              'VariableNames', {'Time', 'S_H1', 'S_H2', 'S_H3', 'S_H4', 'S_A', 'E_H1', 'E_H2', 'E_H3', 'E_H4', 'E_A',...
                                'IS_H1', 'IS_H2', 'IS_H3', 'IS_H4', 'IS_A',... % M9
                                'I1_H1', 'I1_H2', 'I1_H3', 'I1_H4', 'I1_A', 'I2_H1', 'I2_H2', 'I2_H3', 'I2_H4', 'I2_A',...
                                'R_H1', 'R_H2', 'R_H3', 'R_H4', 'R_A',... 
                                'P_VC', 'P_VU',...
                                'S_VC', 'S_VU',...
                                'G_VC', 'G_VU',...
                                'E1_VC', 'E1_VU',...
                                'E2_VC', 'E2_VU',...
                                'E3_VC', 'E3_VU',...
                                'I_VC', 'I_VU',...
                                'AreaCovered','AreaUncovered'});
%    T(1)
%                            Classes([1 2 end],:)
    %Y 
    for y = 1 : Y%length(Data.Years) % Y-1
        s = find(floor(double(AdjustedModelScreeningTime)) == Data.Years(y));
        ActiveMS(y) = sum(ActiveS(s)); % M9
        ActiveM1(y) = sum(Active1(s));
        ActiveM2(y) = sum(Active2(s));
        ActiveMFP(y) = sum(ActiveFP(s));
        PassiveM1(y) = sum(Passive1(s));
        PassiveM2(y) = sum(Passive2(s));
        DeathsM(y) = sum(Deaths(s));
        PersonYrsMS(y) = sum(PersonYrsS(s)); % M9
        PersonYrsM1(y) = sum(PersonYrs1(s));
        PersonYrsM2(y) = sum(PersonYrs2(s));
        AnimalYrsM(y) = sum(AnimalYrs(s));
        MeanPrevPctMH(y) = sum(MeanPrevPctH(s));
        MeanPrevPctMS(y) = sum(MeanPrevPctS(s));
        MeanPrevPctMA(y) = sum(MeanPrevPctA(s));
        MeanPrevPctMV(y) = sum(MeanPrevPctV(s));
        MeanPrevPctMVsal(y) = sum(MeanPrevPctVsal(s));
        NewInfHM(y) = sum(NewInfH(s));
        NewInfAM(y) = sum(NewInfA(s));
        PerfectSpec(y) = mean(Spec(s));
        Transmission(y) = mean(Trans(s));
        Infection(y) = mean(Inf(s));
        RDTMS(y) = sum(RDTS(s));
        RDTM1(y) = sum(RDT1(s));
        RDTM2(y) = sum(RDT2(s));
        RDTMFP(y) = sum(RDTFP(s));
    end
    Aggregate = table(Data.Years', ActiveMS', ActiveM1', ActiveM2', ActiveMFP', PassiveM1', PassiveM2', DeathsM', PersonYrsMS', PersonYrsM1', PersonYrsM2', AnimalYrsM', MeanPrevPctMH', MeanPrevPctMS', MeanPrevPctMA', MeanPrevPctMV', MeanPrevPctMVsal', NewInfHM', NewInfAM', Transmission', Infection', PerfectSpec', RDTMS', RDTM1', RDTM2', RDTMFP', ...
                'VariableNames', {'Year', 'ActiveMS', 'ActiveM1', 'ActiveM2', 'ActiveMFP', 'PassiveM1', 'PassiveM2', 'DeathsM', 'PersonYrsMS', 'PersonYrsM1', 'PersonYrsM2', 'AnimalYrsM', 'MeanPrevPctH', 'MeanPrevPctS', 'MeanPrevPctA', 'MeanPrevPctV', 'MeanPrevPctVsal', 'NewInfHM', 'NewInfAM', 'Transmission', 'Infection', 'PerfectSpec', 'RDTMS', 'RDTM1', 'RDTM2', 'RDTMFP'}); % M9
    %Aggregate = struct('Year', Data.Year, 'ActiveM1', ActiveM1, 'ActiveM2', ActiveM2, 'PassiveM1', PassiveM1, 'PassiveM2',PassiveM2, 'DeathsM', DeathsM,...
    %                   'PersonYrsM1', PersonYrsM1, 'PersonYrsM2', PersonYrsM2, 'NewInfM', NewInfM);
    
end
% Main ODE code
function dPop = diffHATmodel(t, pop, parameter) % M9



%Set to 0 if the first deployment hasn't happened yet
if isempty(parameter.DeploymentTimesDays) || t < parameter.DeploymentTimesDays(1)
    f_T=[0; 0];
    infection_coverage = 0;
else
    %Find the time of the latest deployment at or before time t
    latest_deployment = find(parameter.DeploymentTimesDays <= t,1,'last');
    latest_deploymenttime = parameter.DeploymentTimesDays(latest_deployment);
    %fprintf('in here')

    f_T = [parameter.DeploymentTargetDiesCombined(latest_deployment) * (1 - 1 / (1 + exp(-parameter.VC_steep* (t - latest_deploymenttime - parameter.VC_change)))); 0];
    infection_coverage = parameter.DeploymentInfectionCoveragesCombined(latest_deployment);
end

%Get populations from inputs
S_H = pop(1:5); E_H = pop(6:10); IS_H = pop(11:15); I1_H = pop(16:20); I2_H = pop(21:25); R_H = pop(26:30);
P_V = pop(31:32); S_V = pop(33:34); G_V = pop(35:36); E1_V=pop(37:38); E2_V=pop(39:40); E3_V=pop(41:42); I_V=pop(43:44);

N_H = S_H + E_H + IS_H + I1_H + I2_H + R_H;
N_V = S_V + G_V + E1_V + E2_V + E3_V + I_V;

dNH = N_H;
dNH(N_H==0) = 1;

%Human infection dynamics 
dS_H = parameter.mu_H .* N_H + parameter.omega_H .* R_H + parameter.omega_IS .* IS_H + parameter.omega_IB .* I1_H - ([infection_coverage, 1 - infection_coverage] * I_V) .* parameter.alpha .* parameter.meff .* parameter.f .* S_H ./ dNH - parameter.mu_H .* S_H;
dE_H = ([infection_coverage, 1 - infection_coverage] * I_V) .* parameter.alpha .* parameter.meff .* parameter.f .* S_H ./ dNH - (parameter.sigma_H + parameter.mu_H) .* E_H;
dIS_H = parameter.sigma_H .* E_H .* (1 - parameter.p_BS) - (parameter.omega_IS + parameter.theta + parameter.mu_H) .* IS_H;
dI1_H = parameter.sigma_H .* E_H .* parameter.p_BS + parameter.theta .* IS_H - (parameter.dailyeta_H(:, floor(mod(t, 365)) + 1) + parameter.phi_H + parameter.mu_H + parameter.omega_IB) .* I1_H; % DailyPS
dI2_H = parameter.phi_H .* I1_H -  (parameter.dailygamma_H(:, floor(mod(t, 365)) + 1) + parameter.mu_H) .* I2_H; % DailyPS
dR_H =  parameter.dailyeta_H(:, floor(mod(t, 365)) + 1) .* I1_H + parameter.dailygamma_H(:, floor(mod(t, 365)) + 1) .* I2_H - (parameter.omega_H + parameter.mu_H) .* R_H; % DailyPS

%Tsetse Infection dynamics
%Pupa
dP_V = parameter.B_V .* N_V - (parameter.xi_V + P_V/parameter.K_V) .* P_V;
%Teneral
dS_V = parameter.xi_V .* parameter.p_survive .* P_V - parameter.alpha .* S_V - parameter.mu_V .* S_V;
%Non-teneral
dG_V = parameter.alpha .* (1 - f_T) .* (1 - sum(parameter.f .* (parameter.x .* IS_H + I1_H + parameter.z .* I2_H) ./ dNH) .* parameter.p_V) .* S_V - parameter.alpha .* ((1 - f_T) .* parameter.epsilon .* sum(parameter.f .* (parameter.x .* IS_H + I1_H + parameter.z.*I2_H) ./ dNH) .* parameter.p_V + f_T) .* G_V - parameter.mu_V .* G_V;
%Exposed
dE1_V = parameter.alpha .* (1 - f_T) .* sum(parameter.f .* (parameter.x .* IS_H + I1_H + parameter.z .* I2_H) ./ dNH) .* parameter.p_V .* (S_V + parameter.epsilon .* G_V) - 3 .* parameter.sigma_V .* E1_V - (parameter.mu_V + parameter.alpha .* f_T) .* E1_V;
dE2_V = 3 .* parameter.sigma_V .* E1_V - (3 .* parameter.sigma_V + parameter.mu_V + parameter.alpha .* f_T) .* E2_V;
dE3_V = 3 .* parameter.sigma_V .* E2_V - (3 .* parameter.sigma_V + parameter.mu_V + parameter.alpha .* f_T) .* E3_V;
%Infected
dI_V  = 3 .* parameter.sigma_V .* E3_V - (parameter.mu_V + parameter.alpha .* f_T) .* I_V;

dAreaCoverage = [0;0];

dPop = [dS_H; dE_H; dIS_H; dI1_H; dI2_H; dR_H; dP_V; dS_V; dG_V; dE1_V; dE2_V; dE3_V; dI_V; dAreaCoverage];

end