%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                               %
%   This code runs forecasting of all strategies considered in the Warwick HAT model                            %
%                                                                                                               %
%   Inputs:                                                                                                     %
%       Data - structure containing location-specific historical data                                           %
%       Paras - structure containing location-specific parameters (fixed, fitted and intervention parameters)   %
%       Strategy - table containing parameters of all strategies                                                %
%       samples - number denoting sample size from ODE                                                          %
%       ReactiveParameters - table containing parameters of all reactive strategies                             %
%                                                                                                               %
%   Outputs:                                                                                                    %
%       Outputs - structure containing yearly aggregated outputs, reactive information and ICs for forcasting   %
%                                                                                                               %
%   Functions required: GetEndemicEq & ODEHATmodel & Cbetabinornd                                               %
%                                                                                                               %
%                                                                                                               %
%                                                                                                               %
%   Notes for Ching-I: (1) Not yet implemented MinASafterScaleup or MinVCafterScaleup in ODE Reactive code      %
%                      (2) Not yet chnaged anything written in UGA_RS document                                  %
%                      (3) Not yet implemented tweaks needed for acozi analysis                                 %
%                                                                                                               %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Outputs = Projection(RunInfo, Data, Paras, Strategy, VCstrats, VCvalues, samples, ReactiveParameters)
    NumStrat = size(Strategy, 1) - RunInfo.StratMin;
    NumRealisations = max(1,RunInfo.RunStochasticRealisations);
    NumReact = size(unique(strtok(ReactiveParameters.Properties.RowNames, '[')), 1) - 1;
    Years = Data.Years(1) : max([Data.Years(end); Strategy.SIMyear]); % all strategis must have the same SIMyear
    MtoAbsScaling = Data.PopGrowth .^ double(Years - Data.PopSizeYear);
    Pop = round(Data.N_H * MtoAbsScaling);
    NumYear = length(Years);
    NumYear0 = length(Data.Years);

    [ActiveIS, Active1, Active2, ActiveSFP, Active1FP, Active2FP, Passive1, Passive2, Deaths, PersonYrsS, PersonYrs1, PersonYrs2, AnimalYrs, MeanPrevPctH, NewInfH, NewInfA, PerfectSpec, Transmission, RDTS, RDT1, RDT2, RDTFP, Infection] = deal(zeros(NumRealisations, NumYear, max(NumStrat, 1))); % M9
    [YEPHP, tLTE, YFiveYearsNoCases, tNRI] = deal(zeros(NumRealisations, max(NumStrat, 1)));
    FittedElimData = struct();
    [FittedElimData.tLTEFittedPeriod, FittedElimData.tNRIFittedPeriod, FittedElimData.LastCaseFittedPeriod, FittedElimData.LastSampledCaseFittedPeriod] = deal(zeros(NumRealisations, max(NumStrat, 1)));
    [SampledActiveS, SampledActive1, SampledActive2, SampledActiveSFP, SampledActive1FP, SampledActive2FP, SampledPassive1, SampledPassive2, SampledDeaths, SampledRDTS, SampledRDT1, SampledRDT2, SampledRDTFP] = deal(zeros(NumRealisations*samples, NumYear, max(NumStrat, 1))); % M9
    SampledYEPHP = zeros(samples*NumRealisations, max(NumStrat, 1));
    SampledYFiveYearsNoCases = zeros(samples*NumRealisations, max(NumStrat, 1));


    EventOutputs = struct();
    EventOutputs.VCdeployment = zeros(NumRealisations, NumYear, max(NumStrat, 1));
    EventOutputs.VCtargetdie = zeros(NumRealisations, NumYear, max(NumStrat, 1));
    EventOutputs.VCinfectioncoverage = zeros(NumRealisations, NumYear, max(NumStrat, 1));
    EventOutputs.VCareacoverage = zeros(NumRealisations, NumYear, max(NumStrat, 1));
    EventOutputs.VClength = zeros(NumRealisations, NumYear, max(NumStrat, 1));
    EventOutputs.AS = zeros(NumRealisations, NumYear, max(NumStrat, 1));


    %% Fitted part

    % Get equilibrium ICs
    [meff, ICs] = GetEndemicEq(Data.N_H, Paras);

    Paras.P_V_star = ICs{10}(1);
    Paras.S_V_star = ICs{11}(1);
    Paras.G_V_star_noinf = ICs{12}(1)+ICs{13}(1)+ICs{14}(1)+ICs{15}(1)+ICs{16}(1);
    Paras.N_V_star = Paras.S_V_star + Paras.G_V_star_noinf;

    endemic_pop_class_props = ICs{4}./sum(ICs{4});

    % Run fitted dynamics
    ProjStrat = table2struct(Strategy('Strat0',:));
    Paras.death = (1-Paras.u) * Paras.gamma_H;
    Paras.effcy = 1;

    ProjStrat.reimportation_pop_class_probs = endemic_pop_class_props;

    
    ProjStrat.DeploymentTimes = [];
    ProjStrat.TotalTargetDies = [];
    ProjStrat.DeploymentAreaCoverages = [];
    ProjStrat.DeploymentInfectionCoverages = [];


    if RunInfo.RunStochasticRealisations > 0
        ProjStrat = TidyProjStrat(ProjStrat);
        [Classes0, Aggregate0, Events0, SampledCases0] = StochasticHATmodel(meff, ICs, Data, Paras, ProjStrat, NumRealisations, RunInfo.StochasticModelOptions);
    else
        [Classes0, Aggregate0] = ODEHATmodel(meff, ICs, Data, Paras, ProjStrat);
    end

    if NumRealisations == 1
        Classes0 = {Classes0};
        Aggregate0 = {Aggregate0};
        if RunInfo.RunStochasticRealisations > 0
            Events0 = {Events0};
            SampledCases0 = {SampledCases0};
        end
    end

    MtoAbsScaling0 = Data.PopGrowth .^ double(Data.Years - Data.PopSizeYear);

    for i_realisation = 1:NumRealisations

        Agg = Aggregate0{i_realisation};
        %Samp = SampledCases0{i_realisation};

        if RunInfo.StratMin == 1
            % Sampling from fitted dynamics
            Pop0 = round(Data.N_H * MtoAbsScaling0);
            ScaledPeopleScreened0 = Data.PeopleScreened ./ MtoAbsScaling0;
            AS = Data.PeopleScreened;
            if RunInfo.RunStochasticRealisations == 0
                % Convert over-dispersion: kappa to rho (intraclass correlation)
                Disp_act = Paras.get_rho_act(Paras, Data.PeopleScreened);
                Disp_act = Disp_act.*(Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2') ./ (Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2' + Agg.ActiveMFP'); %M9
                ActiveS = Cbetabinornd(repmat(Data.PeopleScreened, samples, 1), repmat((Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2' + Agg.ActiveMFP') ./ ScaledPeopleScreened0, samples, 1), repmat(Disp_act, samples, 1)); % M9
                ActiveS1 = Cbinornd(ActiveS, repmat((Agg.ActiveM1' + Paras.S1givenFP * Agg.ActiveMFP') ./ (Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2'+ Agg.ActiveMFP'), samples, 1)); % M9
                ActiveS1FP = Cbinornd(ActiveS1, repmat(Paras.S1givenFP * Agg.ActiveMFP' ./ (Agg.ActiveM1' + Paras.S1givenFP * Agg.ActiveMFP'), samples, 1));
                ActiveS2 = Cbinornd(ActiveS - ActiveS1, repmat(Agg.ActiveM2' + (1-Paras.S1givenFP) * Agg.ActiveMFP', samples, 1) ./ (repmat(Agg.ActiveMS' + Agg.ActiveM2' + (1-Paras.S1givenFP) * Agg.ActiveMFP', samples, 1))); % M9
                ActiveS2FP = Cbinornd(ActiveS2, repmat((1 - Paras.S1givenFP) * Agg.ActiveMFP' ./ (Agg.ActiveM2' + (1 - Paras.S1givenFP) * Agg.ActiveMFP'), samples, 1));
                ActiveSS = ActiveS - ActiveS1 - ActiveS2; % M9
                %ActiveSSFP = zeros(size(ActiveSS)); % M9
                %PassiveS = Cbetabinornd(repmat(Pop0, samples, 1), repmat((Agg.PassiveM1' + Agg.PassiveM2') / Data.N_H, samples, 1), repmat(Paras.disp_pass, samples, NumYear0));
                if any(strcmp(fieldnames(Paras),'kappa_pass'))
                    Disp_pass = (Paras.kappa_pass-1)./(Pop0-1);
                else
                    Disp_pass = repmat(Paras.disp_pass,size(Pop0));
                end

                PassiveS = Cbetabinornd(repmat(Pop0, samples, 1), ...
                                        repmat((Agg.PassiveM1' + Agg.PassiveM2') / Data.N_H, samples, 1), ...
                                        repmat(Paras.get_rho_pass(Paras, Pop0), samples, 1));
                PassiveS1 = Cbinornd(PassiveS, repmat(Agg.PassiveM1' ./ (Agg.PassiveM1' + Agg.PassiveM2'), samples, 1));
                PassiveS2 = PassiveS - PassiveS1;
                DeathsS = Cbinornd(repmat(Pop0, samples, 1), repmat(Agg.DeathsM' / Data.N_H, samples, 1));
            else
                Samp = SampledCases0{i_realisation};
                ActiveSS = Samp.ActiveS + Samp.ActiveSFP;
                ActiveS1 = Samp.Active1 + Samp.Active1FP;
                ActiveS2 = Samp.Active2 + Samp.Active2FP;
                ActiveS1FP = Samp.Active1FP;
                ActiveS2FP = Samp.Active2FP;
                PassiveS1 = Samp.Passive1;
                PassiveS2 = Samp.Passive2;
                DeathsS = Samp.Deaths;
            end

            sample_range = (i_realisation - 1) * samples + (1:samples);

            for s = 1 : max(NumStrat, 1)
                % fitted ODE
                ActiveIS(i_realisation,1:NumYear0,s) = Agg.ActiveMS' .* MtoAbsScaling0; % M9
                Active1(i_realisation,1:NumYear0,s) = (Agg.ActiveM1 + Paras.S1givenFP * Agg.ActiveMFP)' .* MtoAbsScaling0;
                Active2(i_realisation,1:NumYear0,s) = (Agg.ActiveM2 + (1 - Paras.S1givenFP) * Agg.ActiveMFP)' .* MtoAbsScaling0; % TODO: Make this stochastic not deterministic
                %ActiveSFP(:,1:NumYear0,s) % M9
                Active1FP(i_realisation,1:NumYear0,s) = Paras.S1givenFP * Agg.ActiveMFP' .* MtoAbsScaling0;
                Active2FP(i_realisation,1:NumYear0,s) = (1 - Paras.S1givenFP) * Agg.ActiveMFP' .* MtoAbsScaling0;
                Passive1(i_realisation,1:NumYear0,s) = Agg.PassiveM1' .* MtoAbsScaling0;
                Passive2(i_realisation,1:NumYear0,s) = Agg.PassiveM2' .* MtoAbsScaling0;
                Deaths(i_realisation,1:NumYear0,s) = Agg.DeathsM' .* MtoAbsScaling0;
                PersonYrsS(i_realisation,1:NumYear0,s) = Agg.PersonYrsMS' .* MtoAbsScaling0; % M9
                PersonYrs1(i_realisation,1:NumYear0,s) = Agg.PersonYrsM1' .* MtoAbsScaling0;
                PersonYrs2(i_realisation,1:NumYear0,s) = Agg.PersonYrsM2' .* MtoAbsScaling0;
                AnimalYrs(i_realisation,1:NumYear0,s) = Agg.AnimalYrsM' .* MtoAbsScaling0;
                if isfield(Agg,'MeanPrevPctH')
                    MeanPrevPctH(i_realisation,1:NumYear0,s) = Agg.MeanPrevPctH';
                else
                    MeanPrevPctH(i_realisation,1:NumYear0,s) = nan([1,NumYear0,1]);
                end
                NewInfH(i_realisation,1:NumYear0,s) = Agg.NewInfHM' .* MtoAbsScaling0;
                NewInfA(i_realisation,1:NumYear0,s) = Agg.NewInfAM' .* MtoAbsScaling0;
                PerfectSpec(i_realisation,1:NumYear0,s) = Agg.PerfectSpec';
                Transmission(i_realisation,1:NumYear0,s) = Agg.Transmission';
                Infection(i_realisation,1:NumYear0,s) = Agg.Infection';

                % fitted sampling
                SampledActiveS(sample_range, 1:NumYear0, s) = ActiveSS; % M9
                SampledActive1(sample_range, 1:NumYear0, s) = ActiveS1;
                SampledActive2(sample_range, 1:NumYear0, s) = ActiveS2;
                %SampledActiveSFP(:, 1:NumYear0, s) = ActiveSSFP; % M9
                SampledActive1FP(sample_range, 1:NumYear0, s) = ActiveS1FP;
                SampledActive2FP(sample_range, 1:NumYear0, s) = ActiveS2FP;
                SampledPassive1(sample_range, 1:NumYear0, s) = PassiveS1;
                SampledPassive2(sample_range, 1:NumYear0, s) = PassiveS2;
                SampledDeaths(sample_range, 1:NumYear0, s) = DeathsS;
            end

            if (RunInfo.RunStochasticRealisations > 0)
                Events = Events0{i_realisation};
    
                % For every VC deployment
                for row = 1:height(Events.VC)
                    event_time = Events.VC.Time(row);
                    event_year = floor(event_time);
    
                    % Find the index of the column
                    event_ix = Years == event_year;
    
                    % As long as targetdie isn't zero
                    if Events.VC.target_die(row) > 0
                        % Save the deployment (if we're doing multiple
                        % units - e.g. targetdie per target, then add
                        % the total number of units
                        EventOutputs.VCdeployment(sample_range,event_ix,:) = EventOutputs.VCdeployment(sample_range,event_ix,:) + Events.VC.num_units(row);
                        if contains(Events.VC.type(row),"reactive")
                            EventOutputs.RVCunits(sample_range,event_ix,:) = EventOutputs.RVCunits(sample_range,event_ix,:) + Events.VC.num_units(row);
                        end
    
                        % Save targetdie. If there are contradictory values
                        % in the same year, save NaN (because this grid
                        % format can't handle two values for one year
                        if EventOutputs.VCtargetdie(sample_range,event_ix,1) ~= 0 && EventOutputs.VCtargetdie(sample_range,event_ix,1) ~= Events.VC.target_die(row)
                            EventOutputs.VCtargetdie(sample_range,event_ix,:) = NaN;
                        else
                            EventOutputs.VCtargetdie(sample_range,event_ix,:) = Events.VC.target_die(row);
                        end
    
                        % These aren't implemented yet, so make them NaN.
                        EventOutputs.VCinfectioncoverage(sample_range,event_ix,:) = NaN;
                        EventOutputs.VCareacoverage(sample_range,event_ix,:) = NaN;
                        EventOutputs.VClength(sample_range,event_ix,:) = NaN;
                    end
                end
    
                % AS events
                for row = 1:height(Events.AS)
                    event_time = Events.AS.Time(row);
                    EventOutputs.AS(sample_range,Years == floor(event_time),:) = EventOutputs.AS(sample_range,Years == floor(event_time),:) + Events.AS.PeopleScreened(row);
                end
                EventOutputs.AS(sample_range,1:NumYear0,:) = round(EventOutputs.AS(sample_range,1:NumYear0,:) .* MtoAbsScaling0);
            end
        else
            % TODO: Make this work in general with StratMin > 1 and RunRealisations > 1
            fitted = load(RunInfo.ProjFilePath('Fitted'));
            sample_range = (i_realisation - 1) * samples + (1:samples);
            SampledActiveS(sample_range, 1:NumYear0, :) = repmat(fitted.SampledActiveS(Paras.PostRows, :), 1, 1, max(NumStrat, 1)); % M9
            SampledActive1(sample_range, 1:NumYear0, :) = repmat(fitted.SampledActive1(Paras.PostRows, :), 1, 1, max(NumStrat, 1));
            SampledActive2(sample_range, 1:NumYear0, :) = repmat(fitted.SampledActive2(Paras.PostRows, :), 1, 1, max(NumStrat, 1));
            SampledPassive1(sample_range, 1:NumYear0, :) = repmat(fitted.SampledPassive1(Paras.PostRows, :), 1, 1, max(NumStrat, 1));
            SampledPassive2(sample_range, 1:NumYear0, :) = repmat(fitted.SampledPassive2(Paras.PostRows, :), 1, 1, max(NumStrat, 1));
        end
    end

    ICs = cell(NumRealisations,17);

    for i_realisation = 1:NumRealisations
        %%% Projection part
        % Get ICs
        Cls = Classes0{i_realisation};
        Agg = Aggregate0{i_realisation};
        pop = Cls(end, :);
        ICs(i_realisation,:) = {[pop.S_H1, pop.S_H2, pop.S_H3, pop.S_H4], [pop.E_H1, pop.E_H2, pop.E_H3, pop.E_H4], [pop.IS_H1, pop.IS_H2, pop.IS_H3, pop.IS_H4], ... % M9
            [pop.I1_H1, pop.I1_H2, pop.I1_H3, pop.I1_H4], [pop.I2_H1, pop.I2_H2, pop.I2_H3, pop.I2_H4], [pop.R_H1, pop.R_H2, pop.R_H3, pop.R_H4],...
            pop.S_A, pop.E_A, pop.I1_A, ...
            [pop.P_VC pop.P_VU], [pop.S_VC pop.S_VU], [pop.G_VC pop.G_VU], [pop.E1_VC pop.E1_VU],...
            [pop.E2_VC pop.E2_VU], [pop.E3_VC pop.E3_VU], [pop.I_VC pop.I_VU], [pop.AreaCovered, pop.AreaUncovered]};
    end

%     if NumRealisations > 1
%         ICs = cell2struct(ICs,["S_H","E_H","IS_H","I1_H","I2_H","R_H","S_A","E_A","I_A","P_V","S_V","G_V","E1_V","E2_V","E3_V","I_V"],2);
%     end
    if NumRealisations > 1
        ICs = cellfun(@(x) vertcat(x{:}),num2cell(ICs,1),'UniformOutput',false); % Put the ICs in a format that the C++ likes
    end

    ProjectionICs = [ICs{1} ICs{7} ICs{2} ICs{8} ICs{3} zeros(NumRealisations,1) ICs{4} ICs{9} ICs{5} zeros(NumRealisations,1) ICs{6} zeros(NumRealisations,1) ICs{10:17}]; % Bring forward to fix the error for running just fitted part

    Data.Years = Data.Years(end) + 1 : max([Data.Years(end); Strategy.SIMyear]); % all strategis must have the same SIMyear
    MtoAbsScaling1 = Data.PopGrowth .^ double(Data.Years - Data.PopSizeYear);
    Pop1 = round(Data.N_H * MtoAbsScaling1);

    ReactInfo = [];
    
    for s = 1 : NumStrat % 1:3:7
        S = ['Strat', num2str(s + RunInfo.StratMin - 1)];
        % Strategy Parameters
        ProjStrat = table2struct(Strategy(S,:));

        % Check for existence of VC strategy file
        if isfield(ProjStrat,"VCstrat")
            VCstratnames = arrayfun(@(LevelLocStr) append("VCstrat_",replace(ProjStrat.VCstrat,"$loc",LevelLocStr)), RunInfo.fullnames);
            VCstrat_found = false;
            for (VCstratname = VCstratnames)
                if isfield(VCstrats,VCstratname)
                    VCstrat = VCstrats.(VCstratname);
                    VCstrat_found = true;
                    break
                end
            end

            if ~VCstrat_found
                error(append("Could not find any VC strategy for any of",join(VCstratnames)));
            end

            VCvalues_found = false;
            for (VCvaluesname = RunInfo.fullnames)
                if any(VCvalues.LocStr == VCvaluesname)
                    VCvalues_local = table2struct(VCvalues(VCvalues.LocStr == VCvaluesname,:));
                    VCvalues_found = true;
                    break
                end
            end

            if ~VCvalues_found
                error(append("Could not find any VC values entry for any of ",join(VCvaluesnames)));
            end
            
            future_deployment_indices = VCstrat.DeploymentTimes >= Data.Years(1);
            ProjStrat.DeploymentTimes = VCstrat.DeploymentTimes(future_deployment_indices);
            ProjStrat.TotalTargetDies = ProcessVCvaluesReplacements(VCstrat.TotalTargetDies(future_deployment_indices),VCvalues_local);
            ProjStrat.DeploymentAreaCoverages = ProcessVCvaluesReplacements(VCstrat.DeploymentAreaCoverages(future_deployment_indices),VCvalues_local);
            ProjStrat.DeploymentInfectionCoverages = ProcessVCvaluesReplacements(VCstrat.DeploymentInfectionCoverages(future_deployment_indices),VCvalues_local);
        else
            error("VCstrat is not specified");
        end

        %%%%%%%%%%%%%%%%%%%%%%
        % WARNING: This code is in two places. Make sure it is also
        % edited in Reactive.m
        %%%%%%%%%%%%%%%%%%%%%%

        Data.PeopleScreened = [];
        ScreeningCapacity = [];
        NewASnum = split(ProjStrat.NewASnum, '_');
        NewASstrat = split(ProjStrat.NewASstrat, '_');
        NewASyear = [ProjStrat.NewASyear Data.Years(end)+1];
        for i = 1 : length(NewASnum)
            yrs = NewASyear(i+1) - NewASyear(i);
            switch NewASnum{i}
                case 'mean'
                    PeopleScreened = Data.MeanPeopleScreened * ones(1, yrs);
                case 'max'
                    PeopleScreened = Data.MaxPeopleScreened * ones(1, yrs);
                case 'intensified'
                    PeopleScreened = Data.IntensifiedPeopleScreened * ones(1, yrs);
                case 'off'
                    PeopleScreened = zeros(1, yrs);
                case 'stop'
                    PeopleScreened = zeros(1, yrs);
                case 'NoGF'
                    PeopleScreened = Data.MinPeopleScreened * ones(1, yrs);
                otherwise
                    if contains(NewASnum{i}, 'atrisk') % AtRisk % WHOlist
                        lis = split(NewASnum(i), '+');
                        as = 0;
                            for l = 1 : length(lis)
                                pct = lis{l};
                                switch pct(end)
                                    case '1'
                                        as = as + round(0.01 * str2num(pct(1 : end - 8)) * Data.PopAtRisk1);
                                    case '2'
                                        as = as + round(0.01 * str2num(pct(1 : end - 8)) * Data.PopAtRisk2);
                                end
                            end
                        PeopleScreened = as * ones(1, yrs);
                    elseif contains(NewASnum{i}, '%') % percentage 'x%'
                        pct = NewASnum{i};
                        PeopleScreened = round(0.01 * str2num(pct(1 : end - 1)) * Data.N_H * MtoAbsScaling0(end - 2 - Data.DeltaGapYear)) * ones(1, yrs);
                    else
                        PeopleScreened = str2num(NewASnum{i}) * ones(1, yrs);
                    end % Isangi
            end
            Data.PeopleScreened = [Data.PeopleScreened PeopleScreened];

            switch NewASstrat{i}
                case 'traditional'
                    SC = Paras.k1 * ones(1, yrs);
                case 'equal'
                    SC = ones(1, yrs);
                case 'high'
                    SC = (Paras.k1 + Paras.k2 + Paras.k4) * ones(1, yrs);
                case 'improved'
                    SC = (Paras.k1 + Paras.k2 + 0.5 * Paras.k3 + 0.5 * Paras.k4) * ones(1, yrs); % ImprovedAS
            end
            ScreeningCapacity = [ScreeningCapacity SC];
        end

        ScaledPeopleScreened1 = Data.PeopleScreened ./ MtoAbsScaling1;
        ModelScreeningFreq = [];
        ModelScreeningTime = [];
        ModelPeopleScreened = [];
        ExpectedScreeningTimes = ceil(ScaledPeopleScreened1 ./ ScreeningCapacity / Data.N_H);
        ExpectedScreeningTimes(ExpectedScreeningTimes == 0) = 1;
        for y = 1 : length(Data.Years)
            freq = 365 / ExpectedScreeningTimes(y);
            time = 1 / ExpectedScreeningTimes(y);
            number = ScaledPeopleScreened1(y) / ExpectedScreeningTimes(y);

            ModelScreeningFreq = [ModelScreeningFreq freq * ones(1, ExpectedScreeningTimes(y))];
            ModelScreeningTime = [ModelScreeningTime Data.Years(y) + (0 : ExpectedScreeningTimes(y) - 1) * time];
            ModelPeopleScreened = [ModelPeopleScreened number * ones(1, ExpectedScreeningTimes(y))];

%             if ScaledPeopleScreened1(y) < Data.N_H * Paras.ScreeningCapacity
%                 ModelScreeningFreq = [ModelScreeningFreq 365];
%                 ModelScreeningTime = [ModelScreeningTime Data.Years(y)];
%                 ModelPeopleScreened = [ModelPeopleScreened round(ScaledPeopleScreened1(y))];
%             else
%                 ModelScreeningFreq = [ModelScreeningFreq 365/2 365/2];
%                 ModelScreeningTime = [ModelScreeningTime Data.Years(y) Data.Years(y)+0.5];
%                 ModelPeopleScreened = [ModelPeopleScreened round(ScaledPeopleScreened1(y)/2) round(ScaledPeopleScreened1(y)/2)];
%             end
        end
        Data.ModelScreeningFreq = ModelScreeningFreq;
        Data.ModelScreeningTime = ModelScreeningTime;
        Data.ModelPeopleScreened = ModelPeopleScreened;

        %%%%%%%%%%%%%%%
        % Ends here %%%
        %%%%%%%%%%%%%%%

        % Update year_spec_100pct if year_spec_100pct == 0 and NewSPECyear ~= 0
        Paras.year_spec_100pct = Paras.year_spec_100pct + (Paras.year_spec_100pct == 0) * ProjStrat.NewSPECyear;

        % Update PPSstart, PPSend, NoPSstart and NoPSend
        if ~isfield(ProjStrat, 'PSintrp')
            ProjStrat.PSintrp = [NewASyear(1), NewASyear(end)];
        end
        switch ProjStrat.NewPS
            case 'full'
                
                Paras.PPSstart = 0;
                Paras.PPSend = 0;
                Paras.NoPSstart = 0;
                Paras.NoPSend = 0;
            case 'PostCATT'
                Paras.PPSstart = ProjStrat.PSintrp(1); %NewASyear(1);
                Paras.PPSend = ProjStrat.PSintrp(2); %NewASyear(end);
                Paras.NoPSstart = 0;
                Paras.NoPSend = 0;
                Paras.PPSlevel = 'PostCATT';
            case 'PreCATT'
                Paras.PPSstart = ProjStrat.PSintrp(1); %NewASyear(1);
                Paras.PPSend = ProjStrat.PSintrp(2); %NewASyear(end);
                Paras.NoPSstart = 0;
                Paras.NoPSend = 0;
                Paras.PPSlevel = 'PreCATT';
            case 'no'
                Paras.PPSstart = 0;
                Paras.PPSend = 0;
                Paras.NoPSstart = ProjStrat.PSintrp(1); %NewASyear(1);
                Paras.NoPSend = ProjStrat.PSintrp(2); %NewASyear(end);
            case 'fitted'
                Paras.PPSstart = ProjStrat.PSintrp(1); %NewASyear(1);
                Paras.PPSend = ProjStrat.PSintrp(2); %NewASyear(end);
                Paras.NoPSstart = 0;
                Paras.NoPSend = 0;
                Paras.PPSlevel = 'fitted';
        end % Isangi



        ProjStrat.reimportation_pop_class_probs = endemic_pop_class_props;

        % Run projected dynamics
        if RunInfo.RunStochasticRealisations > 0
            ProjStrat = TidyProjStrat(ProjStrat);
            [Classes1, Aggregate1, Events1, SampledCases1] = StochasticHATmodel(meff, ICs, Data, Paras, ProjStrat, NumRealisations, RunInfo.StochasticModelOptions);
        else
            [Classes1, Aggregate1] = ODEHATmodel(meff, ICs, Data, Paras, ProjStrat);
        end

        if NumRealisations == 1
            Classes1 = {Classes1};
            Aggregate1 = {Aggregate1};
            if RunInfo.RunStochasticRealisations > 0
                Events1 = {Events1};
                SampledCases1 = {SampledCases1};
            end
        end

        for i_realisation = 1:NumRealisations

            Agg = Aggregate1{i_realisation};

            sample_rows = (samples*(i_realisation-1)+1):((samples*i_realisation));

            % Projected ODE dynamics
            % Active1(i_realisation,NumYear0+1:end,s) = Agg.ActiveM1' .* MtoAbsScaling1;
            % Active2(i_realisation,NumYear0+1:end,s) = Agg.ActiveM2' .* MtoAbsScaling1;
            ActiveIS(i_realisation,NumYear0+1:end,s) = (Agg.ActiveMS)' .* MtoAbsScaling1; % M9
            Active1(i_realisation,NumYear0+1:end,s) = (Agg.ActiveM1 + Paras.S1givenFP * Agg.ActiveMFP)' .* MtoAbsScaling1;
            Active2(i_realisation,NumYear0+1:end,s) = (Agg.ActiveM2 + (1 - Paras.S1givenFP) * Agg.ActiveMFP)' .* MtoAbsScaling1;
            %ActiveSFP(i_realisation,NumYear0+1:end,s); % M9
            Active1FP(i_realisation,NumYear0+1:end,s) = Paras.S1givenFP * Agg.ActiveMFP' .* MtoAbsScaling1;
            Active2FP(i_realisation,NumYear0+1:end,s) = (1 - Paras.S1givenFP) * Agg.ActiveMFP' .* MtoAbsScaling1;
            Passive1(i_realisation,NumYear0+1:end,s) = Agg.PassiveM1' .* MtoAbsScaling1;
            Passive2(i_realisation,NumYear0+1:end,s) = Agg.PassiveM2' .* MtoAbsScaling1;
            Deaths(i_realisation,NumYear0+1:end,s) = Agg.DeathsM' .* MtoAbsScaling1;
            PersonYrsS(i_realisation,NumYear0+1:end,s) = Agg.PersonYrsMS' .* MtoAbsScaling1; % M9
            PersonYrs1(i_realisation,NumYear0+1:end,s) = Agg.PersonYrsM1' .* MtoAbsScaling1;
            PersonYrs2(i_realisation,NumYear0+1:end,s) = Agg.PersonYrsM2' .* MtoAbsScaling1;
            AnimalYrs(i_realisation,NumYear0+1:end,s) = Agg.AnimalYrsM' .* MtoAbsScaling1;
            NewInfH(i_realisation,NumYear0+1:end,s) = Agg.NewInfHM' .* MtoAbsScaling1;
            NewInfA(i_realisation,NumYear0+1:end,s) = Agg.NewInfAM' .* MtoAbsScaling1;
            PerfectSpec(i_realisation,NumYear0+1:end,s) = Agg.PerfectSpec';
            Transmission(i_realisation,NumYear0+1:end,s) = Agg.Transmission';
            RDTS(i_realisation,NumYear0+1:end,s) = Agg.RDTMS' .* MtoAbsScaling1; % M9
            RDT1(i_realisation,NumYear0+1:end,s) = Agg.RDTM1' .* MtoAbsScaling1;
            RDT2(i_realisation,NumYear0+1:end,s) = Agg.RDTM2' .* MtoAbsScaling1;
            RDTFP(i_realisation,NumYear0+1:end,s) = Agg.RDTMFP' .* MtoAbsScaling1;
            Infection(i_realisation,NumYear0+1:end,s) = Agg.Infection';

            % Sampling from projected dynamics

            %Amended to include switch in overdispersion once all FP and
            %seperate FP output from model
    %         Disp_act = Paras.disp_act * (Agg.ActiveM1' + Agg.ActiveM2') ./ (Agg.ActiveM1' + Agg.ActiveM2' + Agg.ActiveMFP');
    %         ActiveS = CCbetbinornd(repmat(Data.PeopleScreened, samples, 1), repmat((Agg.ActiveM1' + Agg.ActiveM2' + Agg.ActiveMFP') ./ ScaledPeopleScreened1, samples, 1), repmat(Disp_act, samples, 1));
    %         ActiveS1 = Cbinornd(ActiveS, repmat((Agg.ActiveM1' + Paras.S1givenFP * Agg.ActiveMFP') ./ (Agg.ActiveM1' + Agg.ActiveM2'+ Agg.ActiveMFP'), samples, 1));
    %         PassiveS = CCbetbinornd(repmat(Pop1, samples, 1), repmat((Agg.PassiveM1' + Agg.PassiveM2') / Data.N_H, samples, 1), repmat(Paras.disp_pass, samples, NumYear - NumYear0));
    %         PassiveS1 = Cbinornd(PassiveS, repmat(Agg.PassiveM1' ./ (Agg.PassiveM1' + Agg.PassiveM2'), samples, 1));
    %         DeathsS = Cbinornd(repmat(Pop1, samples, 1), repmat(Agg.DeathsM' / Data.N_H, samples, 1));
            if RunInfo.RunStochasticRealisations == 0
                % Convert over-dispersion: kappa to rho (intraclass correlation)
                Disp_act = Paras.get_rho_act(Paras, Data.PeopleScreened);
                Disp_act = Disp_act .* (Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2') ./ (Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2' + Agg.ActiveMFP'); % M9
                ActiveS = Cbetabinornd(repmat(Data.PeopleScreened, samples, 1), repmat((Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2' + Agg.ActiveMFP') ./ ScaledPeopleScreened1, samples, 1), repmat(Disp_act, samples, 1)); % M9
                ActiveS1 = Cbinornd(ActiveS, repmat((Agg.ActiveM1' + Paras.S1givenFP * Agg.ActiveMFP') ./ (Agg.ActiveMS' + Agg.ActiveM1' + Agg.ActiveM2'+ Agg.ActiveMFP'), samples, 1)); % M9
                ActiveS1FP = Cbinornd(ActiveS1, repmat(Paras.S1givenFP * Agg.ActiveMFP' ./ (Agg.ActiveM1' + Paras.S1givenFP * Agg.ActiveMFP'), samples, 1));
                ActiveS2 = Cbinornd(ActiveS - ActiveS1, repmat(Agg.ActiveM2' + (1-Paras.S1givenFP) * Agg.ActiveMFP',samples,1) ./ (Agg.ActiveMS' + Agg.ActiveM2' + (1-Paras.S1givenFP) * Agg.ActiveMFP')); % M9
                ActiveS2FP = Cbinornd(ActiveS2, repmat((1 - Paras.S1givenFP) * Agg.ActiveMFP' ./ (Agg.ActiveM2' + (1 - Paras.S1givenFP) * Agg.ActiveMFP'), samples, 1));
                ActiveSS = ActiveS - ActiveS1 - ActiveS2; % M9
                %ActiveSSFP = zeros(size(ActiveSS)); % M9
                %PassiveS = Cbetabinornd(repmat(Pop1, samples, 1), repmat((Agg.PassiveM1' + Agg.PassiveM2') / Data.N_H, samples, 1), repmat(Paras.disp_pass, samples, NumYear - NumYear0));
                PassiveS = Cbetabinornd(repmat(Pop1, samples, 1), ...
                                        repmat((Agg.PassiveM1' + Agg.PassiveM2') / Data.N_H, samples, 1), ...
                                        repmat(Paras.get_rho_pass(Paras, Pop1), samples, 1));
                PassiveS1 = Cbinornd(PassiveS, repmat(Agg.PassiveM1' ./ (Agg.PassiveM1' + Agg.PassiveM2'), samples, 1));
                PassiveS2 = PassiveS - PassiveS1;
                DeathsS = Cbinornd(repmat(Pop1, samples, 1), repmat(Agg.DeathsM' / Data.N_H, samples, 1));

                [RDTSS, RDTS1, RDTS2, RDTSFP] = deal(zeros(size(ActiveS))); % M9

                if ProjStrat.STyear ~= 0
                    Y = find(Data.Years >= ProjStrat.STyear, 1);
                    if strcmp(RunInfo.ProjMethod,"DetProj")
                        RDTSS(sample_rows, Y:end) = ActiveSS(:, Y:end) + Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat((Agg.RDTMS(Y:end)' - Agg.ActiveMS(Y:end)') ./ ScaledPeopleScreened1(Y:end), samples, 1));
                        RDTS1(sample_rows, Y:end) = ActiveS1(:, Y:end) + Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat((Agg.RDTM1(Y:end)' - Agg.ActiveM1(Y:end)') ./ ScaledPeopleScreened1(Y:end), samples, 1));
                        RDTS2(sample_rows, Y:end) = ActiveS2(:, Y:end) + Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat((Agg.RDTM2(Y:end)' - Agg.ActiveM2(Y:end)') ./ ScaledPeopleScreened1(Y:end), samples, 1));
                        RDTSFP(sample_rows, Y:end) = Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat(1 - ProjStrat.SpecRDT, samples, length(Data.Years) - Y + 1));
                    else
                        RDTSS(Y:end) = ActiveSS(:, Y:end) + Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat((Agg.RDTMS(Y:end)' - Agg.ActiveMS(Y:end)') ./ ScaledPeopleScreened1(Y:end), samples, 1));
                        RDTS1(Y:end) = ActiveS1(:, Y:end) + Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat((Agg.RDTM1(Y:end)' - Agg.ActiveM1(Y:end)') ./ ScaledPeopleScreened1(Y:end), samples, 1));
                        RDTS2(Y:end) = ActiveS2(:, Y:end) + Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat((Agg.RDTM2(Y:end)' - Agg.ActiveM2(Y:end)') ./ ScaledPeopleScreened1(Y:end), samples, 1));
                        RDTSFP(Y:end) = Cbinornd(repmat(Data.PeopleScreened(Y:end), samples, 1), repmat(1 - ProjStrat.SpecRDT, samples, length(Data.Years) - Y + 1));
                    end
                end
            else
                Samp = SampledCases1{i_realisation};
                ActiveSS = Samp.ActiveS + Samp.ActiveSFP;
                ActiveS1 = Samp.Active1 + Samp.Active1FP;
                ActiveS2 = Samp.Active2 + Samp.Active2FP;
                ActiveS1FP = Samp.Active1FP;
                ActiveS2FP = Samp.Active2FP;
                PassiveS1 = Samp.Passive1;
                PassiveS2 = Samp.Passive2;
                DeathsS = Samp.Deaths;
                RDTSS = Samp.RDTS;
                RDTS1 = Samp.RDT1;
                RDTS2 = Samp.RDT2;
                RDTSFP = Samp.RDTSFP+Samp.RDT1FP+Samp.RDT2FP;
            end

            SampledActiveS(sample_rows, NumYear0+1:end, s) = ActiveSS; % M9
            SampledActive1(sample_rows, NumYear0+1:end, s) = ActiveS1;
            SampledActive2(sample_rows, NumYear0+1:end, s) = ActiveS2; % M9
            %SampledActiveSFP(sample_rows, NumYear0+1:end, s) = ActiveSSFP; % M9
            SampledActive1FP(sample_rows, NumYear0+1:end, s) = ActiveS1FP;
            SampledActive2FP(sample_rows, NumYear0+1:end, s) = ActiveS2FP;
            SampledPassive1(sample_rows, NumYear0+1:end, s) = PassiveS1;
            SampledPassive2(sample_rows, NumYear0+1:end, s) = PassiveS2;
            SampledDeaths(sample_rows, NumYear0+1:end, s) = DeathsS;
            SampledRDTS(sample_rows, NumYear0+1:end, s) = RDTSS; % M9
            SampledRDT1(sample_rows, NumYear0+1:end, s) = RDTS1;
            SampledRDT2(sample_rows, NumYear0+1:end, s) = RDTS2;
            SampledRDTFP(sample_rows, NumYear0+1:end, s) = RDTSFP;


            Aggregate = vertcat(Aggregate0{i_realisation},Aggregate1{i_realisation});
            
            if (RunInfo.RunStochasticRealisations > 0)

                Events = Events0{i_realisation};
                for (field = string(fieldnames(Events))')
                    Events.(field) = vertcat(Events.(field),Events1{i_realisation}.(field));
                end
                % Elimination years
                tLTE(i_realisation,s) = max([Events.Infection.Time;-inf]);
                tNRI(i_realisation,s) = min([max(Events.Elimination.Time(Events.Elimination.Category=="Both"));inf]);

                FittedElimData.tLTEFittedPeriod(i_realisation,s) = max([Events0{i_realisation}.Infection.Time;-inf]);
                FittedElimData.tNRIFittedPeriod(i_realisation,s) = min([max(Events0{i_realisation}.Elimination.Time(Events0{i_realisation}.Elimination.Category=="Both"));inf]);

                Cases = sum(Aggregate{:, {'ActiveMS', 'ActiveM1','ActiveM2', 'ActiveMFP', 'PassiveM1','PassiveM2'}}, 2);
                CasesLastFiveYears = Cases + [NaN; Cases(1:end-1)] + [NaN(2,1); Cases(1:end-2)] + [NaN(3,1); Cases(1:end-3)] + [NaN(4,1); Cases(1:end-4)];
                SampledCases = SampledActiveS(sample_rows,:,s) + SampledActive1(sample_rows,:,s) + SampledActive2(sample_rows,:,s) + SampledPassive1(sample_rows,:,s) + SampledPassive2(sample_rows,:,s); % M9
                SampledCasesLastFiveYears = SampledCases + [NaN(samples,1) SampledCases(:,1:end-1)] + [NaN(samples,2) SampledCases(:,1:end-2)] + [NaN(samples,3) SampledCases(:,1:end-3)] + [NaN(samples,4) SampledCases(:,1:end-4)];

                LastYearFittedPeriod = min([Data.GapYear-1 NumYear0]); % GapYear nor GapYear(1) to avoid an index out of bounds error if GapYear is empty. GapYear is monotonically increasing anyway so this doesn't cause any issues
                FittedElimData.LastCaseFittedPeriod(i_realisation,s) = max([find(Cases(1:LastYearFittedPeriod)>0,1,'last') -inf]) + Years(1) - 1;
                FittedElimData.LastSampledCaseFittedPeriod(i_realisation,s) = max([find(SampledCases(1:LastYearFittedPeriod)>0,1,'last') -inf]) + Years(1) - 1;

                YEPHP(i_realisation,s) = max([find(Cases * 10000 >= Data.N_H, 1, 'last') 0]) + Years(1); % M9
                YFiveYearsNoCases(i_realisation,s) = min([find(CasesLastFiveYears' == 0 & (Years > FittedElimData.LastCaseFittedPeriod(i_realisation,s) + 5), 1) Inf]) + Years(1);
                SampledYEPHP(sample_rows, s) = table2array(rowfun(@(SampledCases)(max([find(SampledCases * 10000 >= Pop, 1, 'last') 0])), table(SampledCases))) + double(Years(1)) * ones(samples, 1);
                SampledYFiveYearsNoCases(sample_rows, s) = table2array(rowfun(@(SampledCasesLastFiveYears)(min([find(SampledCasesLastFiveYears == 0 & (Years > FittedElimData.LastSampledCaseFittedPeriod(i_realisation,s) + 5), 1) Inf]) + Years(1)), table(SampledCasesLastFiveYears))) + double(Years(1)) * ones(samples, 1);

            else
                tLTE(i_realisation,s) = nan();
                tNRI(i_realisation,s) = nan();
                YEPHP(sample_rows, s) = nan();
                YFiveYearsNoCases(sample_rows, s) = nan();
                SampledYEPHP(sample_rows, s) = nan();
                SampledYFiveYearsNoCases(sample_rows, s) = nan();
            end
            
            if RunInfo.RunStochasticRealisations > 0
                Events = Events1{i_realisation};
    
                % For every VC deployment
                for row = 1:height(Events.VC)
                    event_time = Events.VC.Time(row);
                    event_year = floor(event_time);
    
                    % Find the index of the column
                    event_ix = Years == event_year;
    
                    % As long as targetdie isn't zero
                    if Events.VC.target_die(row) > 0
                        % Save the deployment (if we're doing multiple
                        % units - e.g. targetdie per target, then add
                        % the total number of units
                        EventOutputs.VCdeployment(sample_rows,event_ix,s) = EventOutputs.VCdeployment(sample_rows,event_ix,s) + Events.VC.num_units(row);
                        if contains(Events.VC.type(row),"reactive")
                            EventOutputs.RVCunits(sample_rows,event_ix,s) = EventOutputs.RVCunits(sample_rows,event_ix,s) + Events.VC.num_units(row);
                        end
    
                        % Save targetdie. If there are contradictory values
                        % in the same year, save NaN (because this grid
                        % format can't handle two values for one year
                        if EventOutputs.VCtargetdie(sample_rows,event_ix,s) ~= 0 && EventOutputs.VCtargetdie(sample_rows,event_ix,s) ~= Events.VC.target_die(row)
                            EventOutputs.VCtargetdie(sample_rows,event_ix,s) = NaN;
                        else
                            EventOutputs.VCtargetdie(sample_rows,event_ix,s) = Events.VC.target_die(row);
                        end
    
                        % These aren't implemented yet, so make them NaN.
                        EventOutputs.VCinfectioncoverage(sample_rows,event_ix,s) = NaN;
                        EventOutputs.VCareacoverage(sample_rows,event_ix,s) = NaN;
                        EventOutputs.VClength(sample_rows,event_ix,s) = NaN;
                    end
                end
    
                % AS events
                for row = 1:height(Events.AS)
                    event_time = Events.AS.Time(row);
                    EventOutputs.AS(sample_rows,Years == floor(event_time),s) = EventOutputs.AS(sample_rows,Years == floor(event_time),s) + Events.AS.PeopleScreened(row);
                end
                EventOutputs.AS(sample_rows, NumYear0+1:end, s) = round(EventOutputs.AS(sample_rows, NumYear0+1:end, s) .* MtoAbsScaling1);
            end
        end

        % Starting info for reactive interactions
        S = ['S', num2str(s + RunInfo.StratMin - 1)];
        StratReactiveParameters = ReactiveParameters(contains(ReactiveParameters.Strat, {strcat(S, '.'), 'All'}), :); % MultiStratInReact
        StratReactiveParameters.Properties.RowNames = strtok(StratReactiveParameters.Properties.RowNames, '['); % MultiStratInReact
        for r = 1 : NumReact
            ReactInfo = [ReactInfo;
                [repmat([s+RunInfo.StratMin-1 r],[NumRealisations 1]) (1:NumRealisations)' repmat([Data.Years(1) NaN NaN nan NaN NaN NaN NaN meff],[NumRealisations 1]) ProjectionICs]
            ];
        end
    end

    if size(ReactInfo, 1) == 0
        ReactInfo = zeros(1, 58); % M9
    end

    % output here
    Outputs = struct('Years', Years, 'ReactInfo', ReactInfo, 'Transmission', Transmission, 'PerfectSpec', PerfectSpec, ...
                     'ActiveS', ActiveIS, 'Active1', Active1, 'Active2', Active2, 'ActiveSFP', ActiveSFP, 'Active1FP', Active1FP, 'Active2FP', Active2FP, 'Passive1', Passive1, 'Passive2', Passive2, ...
                     'Deaths', Deaths, 'PersonYrsS', PersonYrsS, 'PersonYrs1', PersonYrs1, 'PersonYrs2', PersonYrs2, 'AnimalYrs', AnimalYrs, 'MeanPrevPctH', MeanPrevPctH, 'NewInfH', NewInfH, 'NewInfA', NewInfA, ...
                     'Infection', Infection, ...
                     'YEPHP', YEPHP, 'tLTE', tLTE, 'YFiveYearsNoCases', YFiveYearsNoCases, 'tNRI', tNRI, 'SampledYEPHP', SampledYEPHP, 'SampledYFiveYearsNoCases', SampledYFiveYearsNoCases, ...
                     'FittedElimData', FittedElimData, ...
                     'SampledActiveS', SampledActiveS, 'SampledActive1', SampledActive1, 'SampledActive2', SampledActive2, 'SampledActiveSFP', SampledActiveSFP, 'SampledActive1FP', SampledActive1FP, 'SampledActive2FP', SampledActive2FP, ...
                     'SampledPassive1', SampledPassive1, 'SampledPassive2', SampledPassive2, ...
                     'SampledDeaths', SampledDeaths, 'ProjectionICs', ProjectionICs, ...
                     'RDTS', RDTS, 'RDT1', RDT1, 'RDT2', RDT2, 'RDTFP', RDTFP, 'SampledRDTS', SampledRDTS, 'SampledRDT1', SampledRDT1, 'SampledRDT2', SampledRDT2, 'SampledRDTFP', SampledRDTFP, ...
                     'VCdeployment', EventOutputs.VCdeployment, 'VCtargetdie', EventOutputs.VCtargetdie, 'VCinfectioncoverage', EventOutputs.VCinfectioncoverage, 'VCareacoverage', EventOutputs.VCareacoverage, 'VClength', EventOutputs.VClength, 'AS', EventOutputs.AS);
end

function ProcessedValues = ProcessVCvaluesReplacements(Values,VCvalues)
    if class(Values) == "double"
        ProcessedValues = Values;
        return
    end
    if class(Values) ~= "string"
        error("VCstrat.Deployment[Area/Infection]Coverages and VCstrat.TotalTargetDie must be either a double array or a string array (not a cell array of chars)");
    end
    ProcessedValues = zeros(size(Values));
    VCvaluesnames = string(fieldnames(VCvalues));
    for i_string=1:numel(Values)
        if any(Values(i_string) == VCvaluesnames)
            ProcessedValues(i_string) = VCvalues.(Values(i_string));
            continue
        end
        ProcessedValues(i_string) = double(Values(i_string));
        if isnan(ProcessedValues(i_string))
            error(join("Could not parse ",ProcessedValues(i_string)," as a VCvalues coverage name or a number."))
        end
    end
end