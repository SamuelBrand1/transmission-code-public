
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                               %
%   This code runs reactive forcasting of a given strategy in the Warwick HAT model                             %
%                                                                                                               %
%   Inputs:                                                                                                     %
%       Data - structure containing location-specific historical data                                           %
%       Paras - structure containing location-specific parameters (fixed, fitted and intervention parameters)   %
%       Strategy - table containing parameters of all strategies                                                %
%       s - number denoting strategy ID                                                                         %
%       ReactiveParameters - table containing parameters of all reactive strategies                             %
%       ReactInfo - table containing key inputs (e.g. year and initial conditions) of reactive interventions    %
%       RunCFS - a cell array determining to run specific CounterFactual scenarios or not                       %
%                                                                                                               %
%   Outputs:                                                                                                    %
%       Outputs - structure containing yearly aggregated outputs, reactive information and ICs for forcasting   %
%                                                                                                               %
%   Functions required: ODEHATmodel & Cbetabinornd                                                              %
%                                                                                                               %
%                                                                                                               %
%                                                                                                               %
%   Notes for Ching-I: (1) Not yet implemented MinASafterScaleup or MinVCafterScaleup in ODE Reactive code      %
%                      (2) Not yet chnaged anything written in UGA_RS document                                  %
%                      (3) Not yet implemented tweaks needed for acozi analysis                                 %
%                                                                                                               %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Outputs = Reactive(RunInfo, Data, Paras, CstrParas, Strategy, s, ReactiveParameters, ReactInfo, RunCFS, FittedElimData)
    %%% All strategies
    load(RunInfo.FitFilePath('Posterior'));
    Fitted = load(RunInfo.ProjFilePath('Fitted'));
    Elim = load(RunInfo.ProjFilePathR('Elimination', 0));
%     alpha0 = Paras.alpha;
%    Spec0 = Paras.specificity;
    Y0 = Fitted.Years(1);

    % Counter-factual correction in Posterior
    if any(strcmp(RunCFS, '2'))
        if sum(ismember(Paras.FittedNames, {'eta_H_amp', 'gamma_H_amp'})) == 2
            Posterior.eta_H_amp(:) = 0;
            Posterior.gamma_H_amp(:) = 0;
        else
            Paras.eta_H_amp = 0;
            Paras.gamma_H_amp = 0;
            warning('eta_H_amp and gamma_H_amp are NOT fitted parameters')
        end
    end

    % Update the constrained parameter
    if size(CstrParas, 1) == 1
        %Posterior.(CstrParas.Notation{:}) = 1 - sum(Posterior{:, ismember(Paras.FittedNames, {'k1','k2','k3','k4'})}, 2);
        Posterior.(CstrParas.Notation{:}) = 1 - sum(Posterior{:, ismember(Posterior.Properties.VariableNames, {'k1','k2','k3','k4'})}, 2); % Masa
        Paras.FittedNames = [Paras.FittedNames CstrParas.Notation];
    end

    % add eta_H_pre_rapid and gamma_H_pre_rapid to Posterior
    if Paras.d_rapid ~= Inf && ismember('eta_H_amp', Paras.FittedNames)
        if ismember('d_change', Paras.FittedNames) % fitted d_change
            Posterior.eta_H_pre_rapid = (1 + Posterior.eta_H_amp ./ (1 + exp(-Posterior.d_steep * (Paras.d_rapid - Posterior.d_change)))) .* Posterior.eta_H;
            Posterior.gamma_H_pre_rapid = (1 + Posterior.gamma_H_amp ./ (1 + exp(-Posterior.d_steep * (Paras.d_rapid - Posterior.d_change)))) .* Posterior.gamma_H;
        elseif ismember('d_steep', Paras.FittedNames) % fixed d_change and fitted d_steep (e.g. Kongo Central)
            Posterior.eta_H_pre_rapid = (1 + Posterior.eta_H_amp ./ (1 + exp(-Posterior.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Posterior.eta_H;
            Posterior.gamma_H_pre_rapid = (1 + Posterior.gamma_H_amp ./ (1 + exp(-Posterior.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Posterior.gamma_H;
        else % fixed d_change and d_steep
            Posterior.eta_H_pre_rapid = (1 + Posterior.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Posterior.eta_H;
            Posterior.gamma_H_pre_rapid = (1 + Posterior.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Posterior.gamma_H;
        end
    else
        Posterior.eta_H_pre_rapid = Posterior.eta_H;
        Posterior.gamma_H_pre_rapid = Posterior.gamma_H;
    end

    % add eta_H_pre_PPS and gamma_H_pre_PPS to Posterior
    if Paras.PPSstart ~= 0 && strcmp(Paras.PPSlevel, 'fitted') && ismember('b_eta_H_PPS', Paras.FittedNames) && ismember('eta_H_amp', Paras.FittedNames)
        if ismember('d_change', Paras.FittedNames) % fitted d_change
            Posterior.eta_H_pre_PPS = (1 + Posterior.eta_H_amp ./ (1 + exp(-Posterior.d_steep .* (Paras.PPSstart - Posterior.d_change)))) .* Posterior.eta_H;
            Posterior.gamma_H_pre_PPS = (1 + Posterior.gamma_H_amp ./ (1 + exp(-Posterior.d_steep .* (Paras.PPSstart - Posterior.d_change)))) .* Posterior.gamma_H;
        elseif ismember('d_steep', Paras.FittedNames) % fixed d_change and fitted d_steep (e.g. Kongo Central)
            Posterior.eta_H_pre_PPS = (1 + Posterior.eta_H_amp ./ (1 + exp(-Posterior.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Posterior.eta_H;
            Posterior.gamma_H_pre_PPS = (1 + Posterior.gamma_H_amp ./ (1 + exp(-Posterior.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Posterior.gamma_H;
        else % fixed d_change and d_steep
            Posterior.eta_H_pre_PPS = (1 + Posterior.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Posterior.eta_H;
            Posterior.gamma_H_pre_PPS = (1 + Posterior.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Posterior.gamma_H;
        end
    else
        Posterior.eta_H_pre_PPS = Posterior.eta_H;
        Posterior.gamma_H_pre_PPS = Posterior.gamma_H;
    end


    %%% Strategy sepcific info
    S = ['Strat', num2str(s)];
    ProjStrat = table2struct(Strategy(S,:));
    load(RunInfo.ProjFilePathSR('Projection', s, 0)) % Years is stored here
    Yrs = [Years Years(end) + 1];

    % AS parameters in the current strategy
    StratPeopleScreened = [];
    ASstrat = {};
    NewASnum = split(ProjStrat.NewASnum, '_');
    NewASstrat = split(ProjStrat.NewASstrat, '_');
    NewASyear = [ProjStrat.NewASyear Years(end)+1];
    for i = 1 : length(NewASnum)
        yrs = NewASyear(i+1) - NewASyear(i);
        switch NewASnum{i}
            case 'mean'
                PS = Data.MeanPeopleScreened * ones(1, yrs);
            case 'max'
                PS = Data.MaxPeopleScreened * ones(1, yrs);
            case 'intensified'
                PS = Data.IntensifiedPeopleScreened * ones(1, yrs);
            case 'off'
                PS = zeros(1, yrs);
            case 'stop'
                PS = zeros(1, yrs);
            otherwise
                %PS = round(0.01 * str2num(ProjStrat.NewASnum(1 : end - 1)) * Data.N_H * Data.PopGrowth ^ (Fitted.Years(end - 2 - Data.DeltaGapYear) - Data.PopSizeYear)) * ones(1, yrs);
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
                    PS = as * ones(1, yrs);
                elseif contains(NewASnum{i}, '%') % percentage 'x%'
                    pct = NewASnum{i};
                    PS = round(0.01 * str2num(pct(1 : end - 1)) * Data.N_H * Data.PopGrowth ^ (Fitted.Years(end - 2 - Data.DeltaGapYear) - Data.PopSizeYear)) * ones(1, yrs);
                else
                    PS = str2num(NewASnum{i}) * ones(1, yrs);
                end % Isangi
        end
        StratPeopleScreened = [StratPeopleScreened PS];

        ASstrat = [ASstrat repmat(NewASstrat(i), 1, yrs)];
    end

    % Update year_spec_100pct if year_spec_100pct == 0 and NewSPECyear ~= 0
    Paras.year_spec_100pct = Paras.year_spec_100pct + (Paras.year_spec_100pct == 0) * ProjStrat.NewSPECyear;

    % Update PPSstart, PPSend, NoPSstart and NoPSend
    switch ProjStrat.NewPS
        case 'full'
            Paras.PPSstart = 0;
            Paras.PPSend = 0;
            Paras.NoPSstart = 0;
            Paras.NoPSend = 0;
        case 'PostCATT'
            Paras.PPSstart = NewASyear(1);
            Paras.PPSend = NewASyear(end);
            Paras.NoPSstart = 0;
            Paras.NoPSend = 0;
            Paras.PPSlevel = 'PostCATT';
        case 'PreCATT'
            Paras.PPSstart = NewASyear(1);
            Paras.PPSend = NewASyear(end);
            Paras.NoPSstart = 0;
            Paras.NoPSend = 0;
            Paras.PPSlevel = 'PreCATT';
        case 'no'
            Paras.PPSstart = 0;
            Paras.PPSend = 0;
            Paras.NoPSstart = NewASyear(1);
            Paras.NoPSend = NewASyear(end);
        case 'fitted'
            Paras.PPSstart = NewASyear(1);
            Paras.PPSend = NewASyear(end);
            Paras.NoPSstart = 0;
            Paras.NoPSend = 0;
            Paras.PPSlevel = 'fitted';
    end % Isangi

    YEPHP = Elim.YEPHP(:, s);
    tLTE = Elim.tLTE(:, s);
    YFiveYearsNoCases = Elim.YFiveYearsNoCases(:, s);
    tNRI = Elim.tNRI(:, s);
    SampledYEPHP = Elim.SampledYEPHP(:, s);
    SampledYFiveYearsNoCases = Elim.SampledYFiveYearsNoCases(:, s);

    %%% Reactive part
    NumReact = size(ReactiveParameters, 1) - 1;
    MtoAbsScaling = Data.PopGrowth .^ double(Years - Data.PopSizeYear);
    Pop = round(Data.N_H * MtoAbsScaling);
    % convert passive over-dispersion from kappa to rho formulation
    Disp_pass = Paras.get_rho_pass(Paras, Pop);
    ActiveIS = ActiveS; % M9
    RVCunits = zeros(size(VCdeployment));
    % Make PSScaleback be the same height but only one wide
    PSScaleback = zeros([size(VCdeployment,1),1]);
    for r = 1 : NumReact
        R = ['React', num2str(r)];
        % Reactive Parameters
        React = table2struct(ReactiveParameters(R,:));
        Outputs.(R) = struct('PostID', PostID, 'SampPostID', SampPostID, 'Years', Years, 'AS', AS, 'VCdeployment', VCdeployment, 'VCtargetdie', VCtargetdie, 'VCcoverage', VCcoverage, 'VClength', VClength, 'RVCunits', RVCunits, 'PSScaleback', PSScaleback, 'Transmission', Transmission, 'PerfectSpec', PerfectSpec, ...
                             'ActiveS', ActiveIS, 'Active1', Active1, 'Active2', Active2, 'ActiveSFP', ActiveSFP, 'Active1FP', Active1FP, 'Active2FP', Active2FP, 'Passive1', Passive1, 'Passive2', Passive2, ...
                             'Deaths', Deaths, 'PersonYrsS', PersonYrsS, 'PersonYrs1', PersonYrs1, 'PersonYrs2', PersonYrs2, 'AnimalYrs', AnimalYrs, 'NewInfH', NewInfH, 'NewInfA', NewInfA, 'Infection', Infection, 'RDTS', RDTS, 'RDT1', RDT1, 'RDT2', RDT2, 'RDTFP', RDTFP, ...
                             'YEPHP', YEPHP, 'tLTE', tLTE, 'YFiveYearsNoCases', YFiveYearsNoCases, 'tNRI', tNRI, 'SampledYEPHP', SampledYEPHP, 'SampledYFiveYearsNoCases', SampledYFiveYearsNoCases,...
                             'SampledActiveS', SampledActiveS, 'SampledActive1', SampledActive1, 'SampledActive2', SampledActive2, 'SampledActiveSFP', SampledActiveSFP, 'SampledActive1FP', SampledActive1FP, 'SampledActive2FP', SampledActive2FP, ...
                             'SampledPassive1', SampledPassive1, 'SampledPassive2', SampledPassive2, 'SampledDeaths', SampledDeaths, ...
                             'SampledRDTS', SampledRDTS, 'SampledRDT1', SampledRDT1, 'SampledRDT2', SampledRDT2, 'SampledRDTFP', SampledRDTFP); % M9
     
        switch React.ReactiveTargetFreq
            case 'AsStrat'
                ReactTargetFreq = StratTargetFreq;
            case 'historical' % UGA_RVC
                ReactTargetFreq = VCstarted * HistTargetFreq + (1 - VCstarted) * StratTargetFreq;
            otherwise
                ReactTargetFreq = React.ReactiveTargetFreq;
        end % ScalingUpVC002only

        if ReactTargetFreq > 0
            switch React.ReactiveTargetCoverage
                case 'AsStrat'
                    ReactTargetDie = StratTargetDie;
                    ReactVCwgt = StratVCwgt;
                    ReactVClgth = StratVClgth;
                case 'historical' % UGA_RVC
                    ReactTargetDie = VCstarted * HistTargetDie + (1 - VCstarted) * StratTargetDie;
                    ReactVCwgt = VCstarted * HistVCwgt + (1 - VCstarted) * StratVCwgt;
                    ReactVClgth = VCstarted * HistVClgth + (1 - VCstarted) * StratVClgth;
                case 'full'
                    ReactTargetDie = StratTargetDie;
                    ReactVCwgt = Paras.FullVCwgt;
                    ReactVClgth = Paras.FullVClgth;
                case 'realistic'
                    ReactTargetDie = StratTargetDie;
                    ReactVCwgt = Paras.RealisticVCwgt;
                    ReactVClgth = Paras.RealisticVClgth;
                case 'scaleback'
                    ReactTargetDie = StratTargetDie;
                    ReactVCwgt =  Paras.VCwgt_scaleback;
                    ReactVClgth = Paras.VClgth_scaleback;
                otherwise
                    ReactTargetDie = StratTargetDie;
                    ReactVCwgt = React.ReactiveTargetCoverage;
                    ReactVClgth = round(Paras.RealisticVClgth * React.ReactiveTargetCoverage / Paras.RealisticVCwgt, 2); % VCoutputs (estimated)
            end % ScaleBackVC
        else
            ReactTargetDie = 0;
            ReactVCwgt = 0;
            ReactVClgth = 0;
        end % ScalingUpVC002only

        % These have been removed because they were broken and aren't
        % necessary for stochastic projections. Note that this means that
        % deterministic reactive projections may now be broken.
        % I'm adding the error message so we don't accidentally generate
        % wrong projections - Sam. Please DO NOT just comment out this
        % error without making sure that the code does all work as
        % intended for running determinsitic reactive projections!!!
        if RunInfo.RunStochasticRealisations == 0
            error("Deterministic reactive projections are no longer supported by this code. See notes by this error message in Reactive.m")
        end

        RunReact = ReactInfo(ReactInfo.Reactive == r, :);
        ReactStats = [];

        NumRealisations = max(1,RunInfo.RunStochasticRealisations);

        for k = 1 : NumRealisations : size(RunReact, 1)
            [s r k];
            % Replace values of fitted parameters in Paras by the values from Posterior
            p = RunReact.Posterior(k);
            for i = 1 : length(Paras.FittedNames)
                Paras.(Paras.FittedNames{i}) = Posterior.(Paras.FittedNames{i})(p);
                %Paras.(Paras.FittedNames{i}) = Posterior{p, i};
            end

            % add eta_H_pre_rapid and gamma_H_pre_rapid to Paras
            Paras.eta_H_pre_rapid = Posterior.eta_H_pre_rapid(p);
            Paras.gamma_H_pre_rapid = Posterior.gamma_H_pre_rapid(p);

            % add eta_H_pre_PPS and gamma_H_pre_PPS to Paras
            Paras.eta_H_pre_PPS = Posterior.eta_H_pre_PPS(p);
            Paras.gamma_H_pre_PPS = Posterior.gamma_H_pre_PPS(p);

            % Rows for replacement
            row = find(PostID == p);
            Srow = find(SampPostID == p, 1) + RunReact.SampleID(k) - 1;

            % Reset historical VC values % UGA_RVC
            Paras.TargetFreq = HistTargetFreq;
            Paras.TargetDie = HistTargetDie;
            Paras.TargetFreq_scaleback = ScalebackTargetFreq;
            Paras.TargetDie_scaleback = ScalebackTargetDie;

            [ASstatus, VCstatus] = deal(ones(1, length(Yrs)));
            ASstatus(RunReact.Year(k) - Years(1) + 1) = RunReact.AS(k);
            VCstatus(RunReact.Year(k) - Years(1) + 1) = RunReact.VC(k);
            SwitchToRS = Years(end) + 1;
            % if RunReact.RS(k) == 1 || StratPeopleScreened(RunReact.Year(k) - Years(1) + 1) == 0 % WHO classic algorithm but screening number is 0
            %     RS = 1;
            %     SwitchToRS = RunReact.Year(k);
            % else
            RS = 0;
            % end % UGA_RS
            OS = 0;
            Y5 = RunReact.Y5(k);
            if RunReact.RVC(k) == 1
                VCstatus(RunReact.Year(k) - Years(1)) = 0;
            end


            YearsOS = [];
            YearsRS = [];
            YearsRVC = [];

            %Paras.alpha = RunReact.alpha(k);
            if RunReact.PerfectSpec(k) == 1
                Paras.specificity = 1;
            end

            if RunInfo.RunStochasticRealisations == 0
                Paras.alpha = Paras.alpha0 * (RunReact.Transmission(k) == 1);
            end

            Paras.death = (1-Paras.u) * Paras.gamma_H;
            Paras.effcy = 1;

            rows = k : 1 : k + NumRealisations - 1;

            meff = RunReact.meff(k);
            ICs = {[RunReact.S_H1(rows), RunReact.S_H2(rows), RunReact.S_H3(rows), RunReact.S_H4(rows)], [RunReact.E_H1(rows), RunReact.E_H2(rows), RunReact.E_H3(rows), RunReact.E_H4(rows)], ...
                   [RunReact.IS_H1(rows), RunReact.IS_H2(rows), RunReact.IS_H3(rows), RunReact.IS_H4(rows)], ... % M9
                   [RunReact.I1_H1(rows), RunReact.I1_H2(rows), RunReact.I1_H3(rows), RunReact.I1_H4(rows)], [RunReact.I2_H1(rows), RunReact.I2_H2(rows), RunReact.I2_H3(rows), RunReact.I2_H4(rows)], ...
                   [RunReact.R_H1(rows), RunReact.R_H2(rows), RunReact.R_H3(rows), RunReact.R_H4(rows)], RunReact.S_A(rows), RunReact.E_A(rows), RunReact.I1_A(rows), ...
                    RunReact.P_V(rows), RunReact.S_V(rows), RunReact.G_V(rows), RunReact.E1_V(rows), RunReact.E2_V(rows), RunReact.E3_V(rows), RunReact.I_V(rows)};

            [~, pre_fiting_ICs] = GetEndemicEq(Data.N_H, Paras);

            endemic_pop_class_props = pre_fiting_ICs{4}./sum(pre_fiting_ICs{4});


            if RunInfo.RunStochasticRealisations == 0
                error("Deterministic reactive projections are unsupported")
            else
                ReactRunData = Data;

                ReactRunData.Years = ReactRunData.Years(end) + 1 : max([ReactRunData.Years(end); Strategy.SIMyear]); % all strategis must have the same SIMyear
                MtoAbsScaling1 = ReactRunData.PopGrowth .^ double(ReactRunData.Years - ReactRunData.PopSizeYear);
                Pop1 = round(ReactRunData.N_H * MtoAbsScaling1);

                ProjStrat = TidyProjStrat(ProjStrat);
                React.ReactiveTargetDie = ReactTargetDie;
                React.ReactiveInfectionCoverage = ReactVCwgt;
                React.ReactiveAreaCoverage = ReactVCwgt;

                React.RyearAS = React.Ryear;
                React.RyearVC = React.Ryear;

                MtoAbsScaling0 = ReactRunData.PopGrowth .^ double(Fitted.Years - ReactRunData.PopSizeYear);



                %%%%%%%%%%%%%%%%%%%%%%
                % WARNING: This code is in two places. Make sure it is also
                % edited in Projection.m
                %%%%%%%%%%%%%%%%%%%%%%

                ReactRunData.PeopleScreened = [];
                ScreeningCapacity = [];
                NewASnum = split(ProjStrat.NewASnum, '_');
                NewASstrat = split(ProjStrat.NewASstrat, '_');
                NewASyear = [ProjStrat.NewASyear ReactRunData.Years(end)+1];
                for i = 1 : length(NewASnum)
                    yrs = NewASyear(i+1) - NewASyear(i);
                    switch NewASnum{i}
                        case 'mean'
                            PeopleScreened = ReactRunData.MeanPeopleScreened * ones(1, yrs);
                        case 'max'
                            PeopleScreened = ReactRunData.MaxPeopleScreened * ones(1, yrs);
                        case 'intensified'
                            PeopleScreened = ReactRunData.IntensifiedPeopleScreened * ones(1, yrs);
                        case 'off'
                            PeopleScreened = zeros(1, yrs);
                        case 'stop'
                            PeopleScreened = zeros(1, yrs);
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
                                PeopleScreened = round(0.01 * str2num(pct(1 : end - 1)) * ReactRunData.N_H * MtoAbsScaling0(end - 2 - ReactRunData.DeltaGapYear)) * ones(1, yrs);
                            else
                                PeopleScreened = str2num(NewASnum{i}) * ones(1, yrs);
                            end % Isangi
                    end
                    ReactRunData.PeopleScreened = [ReactRunData.PeopleScreened PeopleScreened];

                    switch NewASstrat{i}
                        case 'traditional'
                            SC = Paras.k1 * ones(1, yrs);
                        case 'equal'
                            SC = ones(1, yrs);
                        case 'high'
                            SC = (Paras.k1 + Paras.k2 + Paras.k4) * ones(1, yrs);
                        case 'improved' % ImprovedAS
                            ScreeningCapacity = (Paras.k1 + Paras.k2 + 0.5 * Paras.k3 + 0.5 * Paras.k4) * ones(1, yrs);
                    end
                    ScreeningCapacity = [ScreeningCapacity SC];
                end

                ScaledPeopleScreened1 = ReactRunData.PeopleScreened ./ MtoAbsScaling1;
                ModelScreeningFreq = [];
                ModelScreeningTime = [];
                ModelPeopleScreened = [];
                ExpectedScreeningTimes = ceil(ScaledPeopleScreened1 ./ ScreeningCapacity / ReactRunData.N_H);
                ExpectedScreeningTimes(ExpectedScreeningTimes == 0) = 1;
                for y = 1 : length(ReactRunData.Years)
                    freq = 365 / ExpectedScreeningTimes(y);
                    time = 1 / ExpectedScreeningTimes(y);
                    number = ScaledPeopleScreened1(y) / ExpectedScreeningTimes(y);

                    ModelScreeningFreq = [ModelScreeningFreq freq * ones(1, ExpectedScreeningTimes(y))];
                    ModelScreeningTime = [ModelScreeningTime ReactRunData.Years(y) + (0 : ExpectedScreeningTimes(y) - 1) * time];
                    ModelPeopleScreened = [ModelPeopleScreened number * ones(1, ExpectedScreeningTimes(y))];

        %             if ScaledPeopleScreened1(y) < ReactRunData.N_H * Paras.ScreeningCapacity
        %                 ModelScreeningFreq = [ModelScreeningFreq 365];
        %                 ModelScreeningTime = [ModelScreeningTime ReactRunData.Years(y)];
        %                 ModelPeopleScreened = [ModelPeopleScreened round(ScaledPeopleScreened1(y))];
        %             else
        %                 ModelScreeningFreq = [ModelScreeningFreq 365/2 365/2];
        %                 ModelScreeningTime = [ModelScreeningTime ReactRunData.Years(y) ReactRunData.Years(y)+0.5];
        %                 ModelPeopleScreened = [ModelPeopleScreened round(ScaledPeopleScreened1(y)/2) round(ScaledPeopleScreened1(y)/2)];
        %             end
                end
                ReactRunData.ModelScreeningFreq = ModelScreeningFreq;
                ReactRunData.ModelScreeningTime = ModelScreeningTime;
                ReactRunData.ModelPeopleScreened = ModelPeopleScreened;

                %%%%%%%%%%%%%%%
                % Ends here %%%
                %%%%%%%%%%%%%%%

                ProjStrat = TidyProjStrat(ProjStrat);
                React = tidyReactiveParameters(React,ProjStrat,Data);
                % TODO: Make this work (specifically VC weight in reactive VC)

                fittedrows = k-1 + (1:NumRealisations);

                React.PreviousCaseYears = Fitted.Years;
                React.PreviousCases = (Fitted.ActiveS(fittedrows,:)+Fitted.Active1(fittedrows,:)+Fitted.Active2(fittedrows,:)+Fitted.Passive1(fittedrows,:)+Fitted.Passive2(fittedrows,:))./MtoAbsScaling0;
                React.PreviousSampledCases = (Fitted.SampledActiveS(fittedrows,:)+Fitted.SampledActive1(fittedrows,:)+Fitted.SampledActive2(fittedrows,:)+Fitted.SampledPassive1(fittedrows,:)+Fitted.SampledPassive2(fittedrows,:));
                React.PreviousScreening = Fitted.AS(k,:);

                RunInfo_copy = RunInfo;
                RunInfo_copy.StochasticModelOptions.base_salt = int32(RunInfo.StochasticModelOptions.base_salt + p);

                ProjStrat.reimportation_pop_class_probs = endemic_pop_class_props;

                [ClassesR,AggregateR,EventsR,SampledCasesR] = StochasticHATmodel(meff, ICs, ReactRunData, Paras, ProjStrat, NumRealisations, RunInfo_copy.StochasticModelOptions, React);


                if NumRealisations == 1
                    ClassesR = {ClassesR};
                    AggregateR = {AggregateR};
                    EventsR = {EventsR};
                    SampledCasesR = {SampledCasesR};
                end

                samples = RunInfo.RunSamples;

                for i_realisation = 1:NumRealisations

                    Agg = AggregateR{i_realisation};
                    Samp = SampledCasesR{i_realisation};

                    sample_rows = ((samples*(i_realisation-1)+1):(samples*i_realisation))+((k-1)*samples);

                    % Projected ODE dynamics
                    Outputs.(R).ActiveIS(sample_rows,:) = repmat((Agg.ActiveMS)' .* MtoAbsScaling1,[samples 1]); % M9
                    Outputs.(R).Active1(sample_rows,:) = repmat((Agg.ActiveM1 + Paras.S1givenFP * Agg.ActiveMFP)' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).Active2(sample_rows,:) = repmat((Agg.ActiveM2 + (1 - Paras.S1givenFP) * Agg.ActiveMFP)' .* MtoAbsScaling1,[samples 1]);
                    %ActiveSFP(i_realisation,:); % M9
                    Outputs.(R).Active1FP(sample_rows,:) = repmat(Paras.S1givenFP * Agg.ActiveMFP' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).Active2FP(sample_rows,:) = repmat((1 - Paras.S1givenFP) * Agg.ActiveMFP' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).Passive1(sample_rows,:) = repmat(Agg.PassiveM1' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).Passive2(sample_rows,:) = repmat(Agg.PassiveM2' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).Deaths(sample_rows,:) = repmat(Agg.DeathsM' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).PersonYrsS(sample_rows,:) = repmat(Agg.PersonYrsMS' .* MtoAbsScaling1,[samples 1]); % M9
                    Outputs.(R).PersonYrs1(sample_rows,:) = repmat(Agg.PersonYrsM1' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).PersonYrs2(sample_rows,:) = repmat(Agg.PersonYrsM2' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).AnimalYrs(sample_rows,:) = repmat(Agg.AnimalYrsM' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).NewInfH(sample_rows,:) = repmat(Agg.NewInfHM' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).NewInfA(sample_rows,:) = repmat(Agg.NewInfAM' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).PerfectSpec(sample_rows,:) = repmat(Agg.PerfectSpec',[samples 1]);
                    Outputs.(R).Transmission(sample_rows,:) = repmat(Agg.Transmission',[samples 1]);
                    Outputs.(R).RDTS(sample_rows,:) = repmat(Agg.RDTMS' .* MtoAbsScaling1,[samples 1]); % M9
                    Outputs.(R).RDT1(sample_rows,:) = repmat(Agg.RDTM1' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).RDT2(sample_rows,:) = repmat(Agg.RDTM2' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).RDTFP(sample_rows,:) = repmat(Agg.RDTMFP' .* MtoAbsScaling1,[samples 1]);
                    Outputs.(R).Infection(sample_rows,:) = repmat(Agg.Infection',[samples 1]);

                    Outputs.(R).SampledActiveS(sample_rows,:) = Samp.ActiveS + Samp.ActiveSFP;
                    Outputs.(R).SampledActive1(sample_rows,:) = Samp.Active1 + Samp.Active1FP;
                    Outputs.(R).SampledActive2(sample_rows,:) = Samp.Active2 + Samp.Active2FP;
                    Outputs.(R).SampledActive1FP(sample_rows,:) = Samp.Active1FP;
                    Outputs.(R).SampledActive2FP(sample_rows,:) = Samp.Active2FP;
                    Outputs.(R).SampledPassive1(sample_rows,:) = Samp.Passive1;
                    Outputs.(R).SampledPassive2(sample_rows,:) = Samp.Passive2;
                    Outputs.(R).SampledDeaths(sample_rows,:) = Samp.Deaths;
                    Outputs.(R).RDTS(sample_rows,:) = Samp.RDTS;
                    Outputs.(R).RDT1(sample_rows,:) = Samp.RDT1;
                    Outputs.(R).RDT2(sample_rows,:) = Samp.RDT2;
                    Outputs.(R).RDTFP(sample_rows,:) = Samp.RDTSFP+Samp.RDT1FP+Samp.RDT2FP;

                    Events = EventsR{i_realisation};

                    % VC events
                    Outputs.(R).VCdeployment(sample_rows,:) = 0;
                    Outputs.(R).VCtargetdie(sample_rows,:) = 0;
                    Outputs.(R).VCcoverage(sample_rows,:) = 0;
                    Outputs.(R).VClength(sample_rows,:) = 0;

                    % For every VC deployment
                    for row = 1:height(Events.VC)
                        event_time = Events.VC.Time(row);
                        event_year = floor(event_time);

                        % Find the index of the column
                        event_ix = Outputs.(R).Years == event_year;

                        % As long as targetdie isn't zero
                        if Events.VC.target_die(row) > 0
                            % Save the deployment (if we're doing multiple
                            % units - e.g. targetdie per target, then add
                            % the total number of units
                            Outputs.(R).VCdeployment(sample_rows,event_ix) = Outputs.(R).VCdeployment(sample_rows,event_ix) + Events.VC.num_units(row);
                            if contains(Events.VC.type(row),"reactive")
                                Outputs.(R).RVCunits(sample_rows,event_ix) = Outputs.(R).RVCunits(sample_rows,event_ix) + Events.VC.num_units(row);
                            end

                            % Save targetdie. If there are contradictory values
                            % in the same year, save NaN (because this grid
                            % format can't handle two values for one year
                            if Outputs.(R).VCtargetdie(sample_rows,event_ix) ~= 0 && Outputs.(R).VCtargetdie(sample_rows,event_ix) ~= Events.VC.target_die(row)
                                Outputs.(R).VCtargetdie(sample_rows,event_ix) = NaN;
                            else
                                Outputs.(R).VCtargetdie(sample_rows,event_ix) = Events.VC.target_die(row);
                            end

                            % These aren't implemented yet, so make them NaN.
                            Outputs.(R).VCcoverage(sample_rows,event_ix) = NaN;
                            Outputs.(R).VClength(sample_rows,event_ix) = NaN;
                        end
                    end

                    % AS events
                    Outputs.(R).AS(sample_rows,:) = 0;
                    for row = 1:height(Events.AS)
                        event_time = Events.AS.Time(row);
                        Outputs.(R).AS(sample_rows,Outputs.(R).Years == floor(event_time)) = Outputs.(R).AS(sample_rows,Outputs.(R).Years == floor(event_time)) + Events.AS.PeopleScreened(row);
                    end
                    Outputs.(R).AS(sample_rows,:) = round(Outputs.(R).AS(sample_rows,:) .* MtoAbsScaling1);

                    % for row = 1:height(Events.RVC)
                    %     event_time = Events.RVC.Time(row);
                    %     Outputs.(R).RVCunits(sample_rows,Outputs.(R).Years == floor(event_time)) = Outputs.(R).RVCunits(sample_rows,Outputs.(R).Years == floor(event_time)) + 1;
                    % end

                    for row = 1:height(Events.PS)
                        event_time = Events.PS.Time(row);
                        event_type = Events.PS.Event(row);
                        if event_type == "Scaleback"
                            % If there is already something saved for this
                            % row's scaleback
                            if Outputs.(R).PSScaleback(sample_rows) > 0
                                error("Recording same scaleback twice. This shouldn't be happening")
                            end
                            Outputs.(R).PSScaleback(sample_rows) = event_time;
                        else
                            error("Unknown PS event type")
                        end
                    end

                    Years = [Fitted.Years,Outputs.(R).Years];

                    j = k - 1 + i_realisation;

                    FittedCases = Fitted.ActiveS(j,:) + Fitted.Active1(j,:) + Fitted.Active2(j,:) + Fitted.Passive1(j,:) + Fitted.Passive2(j,:);
                    FittedSampledCases = Fitted.SampledActiveS(sample_rows,:) + Fitted.SampledActive1(sample_rows,:) + Fitted.SampledActive2(sample_rows,:) + Fitted.SampledPassive1(sample_rows,:) + Fitted.SampledPassive2(sample_rows,:);
                    ReactiveCases = Outputs.(R).ActiveS(j,:) + Outputs.(R).Active1(j,:) + Outputs.(R).Active2(j,:) + Outputs.(R).Passive1(j,:) + Outputs.(R).Passive2(j,:);
                    ReactiveSampledCases = Outputs.(R).SampledActiveS(sample_rows,:) + Outputs.(R).SampledActive1(sample_rows,:) + Outputs.(R).SampledActive2(sample_rows,:) + Outputs.(R).SampledPassive1(sample_rows,:) + Outputs.(R).SampledPassive2(sample_rows,:);
   
                    switch ProjStrat.CaseDef
                        case {'Parasitol','ExcFPs'}
                            FittedCases = FittedCases - Fitted.Active1FP(j,:) - Fitted.Active2FP(j,:);
                            FittedSampledCases = FittedSampledCases - Fitted.SampledActive1FP(sample_rows,:) - Fitted.SampledActive2FP(sample_rows,:);
                            ReactiveCases = ReactiveCases - Outputs.(R).Active1FP(j,:) - Outputs.(R).Active2FP(j,:);
                            ReactiveSampledCases = ReactiveSampledCases - Outputs.(R).SampledActive1FP(sample_rows,:) - Outputs.(R).SampledActive2FP(sample_rows,:);
                        case {'Serol','IncFPs'}
                            % do nothing
                    end

                    Cases = [repelem(FittedCases,samples,1) ReactiveCases];
                    SampledCases = [FittedSampledCases ReactiveSampledCases];
                    NewInfH = [repelem(Fitted.NewInfH,samples,1) Outputs.React1.NewInfH];
                    NewInfA = [repelem(Fitted.NewInfA,samples,1) Outputs.React1.NewInfA];

                    Outputs.(R).tLTE(j) = max([Events.Infection.Time;FittedElimData.tLTEFittedPeriod(j,s)]);
                    Outputs.(R).tNRI(j) = min([max(Events.Elimination.Time(Events.Elimination.Category=="Both")),FittedElimData.tNRIFittedPeriod(j,s)]);

                    CasesLastFiveYears = Cases + [NaN Cases(1:end-1)] + [NaN(1,2) Cases(1:end-2)] + [NaN(1,3) Cases(1:end-3)] + [NaN(1,4) Cases(1:end-4)];
                    SampledCasesLastFiveYears = SampledCases(:,:) + [NaN(samples,1) SampledCases(:,1:end-1)] + [NaN(1,2) SampledCases(:,1:end-2)] + [NaN(1,3) SampledCases(:,1:end-3)] + [NaN(1,4) SampledCases(:,1:end-4)];

                    Outputs.(R).YEPHP(j) = max([find(Cases * 10000 >= ReactRunData.N_H, 1, 'last') 0]) + Years(1);
                    Outputs.(R).YFiveYearsNoCases(j) = min([find(CasesLastFiveYears == 0 & (Years > FittedElimData.LastCaseFittedPeriod(j,s) + 5), 1) Inf]) + Years(1);
                    Outputs.(R).SampledYEPHP(j) = max([find(SampledCases * 10000 >= ReactRunData.N_H, 1, 'last') 0]) + Years(1);
                    Outputs.(R).SampledYFiveYearsNoCases(j) = min([find(SampledCasesLastFiveYears == 0 & (Years > FittedElimData.LastSampledCaseFittedPeriod(j,s) + 5), 1) Inf]) + Years(1);
                end

                if (Fitted.Years(end) + 1 ~= Outputs.(R).Years(1))
                    error("For some reason the reactive isn't immediately following the fitted. This breaks LTE calculation")
                end
            end
        end

        % Post-processing of NewInf (NewInf = 0 after EoT rather than after EoI)
        %Outputs.(R).NewInf(Outputs.(R).NewInf < Paras.EOTthreshold) = 0;

        % Recalculate PEPHP and PEOT
        for y = 1 : length(Elim.ElimByYears)
            Y = Elim.ElimByYears(y);
            Outputs.(R).PEPHP(Y - Elim.ElimByYears(1) + 1) = mean(Outputs.(R).YEPHP <= Y);
            Outputs.(R).PLTE(Y - Elim.ElimByYears(1) + 1) = mean(floor(Outputs.(R).tLTE) <= Y);
            Outputs.(R).PFiveYearsNoCases(Y - Elim.ElimByYears(1) + 1) = mean(Outputs.(R).YFiveYearsNoCases <= Y);
            Outputs.(R).PNRI(Y - Elim.ElimByYears(1) + 1) = mean(floor(Outputs.(R).tNRI) <= Y);
            Outputs.(R).SampledPEPHP(Y - Elim.ElimByYears(1) + 1) = mean(Outputs.(R).SampledYEPHP <= Y);
            Outputs.(R).SampledPFiveYearsNoCases(Y - Elim.ElimByYears(1) + 1) = mean(Outputs.(R).SampledYFiveYearsNoCases <= Y);
        end
        Outputs.(R).ElimByYears = Elim.ElimByYears;

        if size(ReactStats, 1) == 0
            ReactStats = zeros(1, 11);
        end
        Outputs.(R).ReactStats = array2table(ReactStats, 'VariableNames', {'PostID', 'RowID', 'RunReactYear', 'SwitchToRS', 'SwitchToRVC', 'FirstOS', 'FirstRS', 'FirstRVC', 'TimesOS', 'TimesRS', 'TimesRVC'});
    end
