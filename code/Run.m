
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                                     %
%   This code processes the raw data, reorganises the parameters and runs the simulations of the Warwick HAT model.   %
%                                                                                                                     %
%   Inputs:                                                                                                           %
%       Cloc - a string in the format of ALPHA-3 country codes                                                        %
%       Lv1loc - an integer, provine/district/focus index for DRC/CIV,GIN,TCD/UGA                                     %
%       Lv2loc - an integer, health zone/county index for DRC/UGA                                                     %
%       Lv3loc - an integer, health area index for DRC                                                                %
%       Model - a cell array containing the model indices                                                             %
%       EndCaseStr
%       EndScrStr
%       ParaStr - a string of 3-digits ID related to parameter settings                                               %
%       StratDefStr
%       MinimumData - an integer indicating the minimum requirement in Data                                           %
%       RunMCMC - an integer determining to run MCMC (1 - from scratch, 2 - re-adapt, or                              %
%                 3 - additional sampling from posterior) or no MCMC (0)                                              %
%       RunPostProcessor - 1 (run PostProcessor) or 0 (do not run PostProcessor)                                      %
%       RunEvidence - integer number of importance samples to use, or 0(skip)                                         %
%       RunEnsProjection
%       RunEnsFromExisting
%       RunProjection - an integer denoting the number of realizations used in Projection                             %
%       StratMin - an integer denoting the first strategy simulated in (Ensemble) Projection                          %
%       RunSamples - an integer denoting the number of samples from ODE                                               %
%       RunReactive - a boolean determining to run Reactive or not                                                    %
%       RunCFS - a cell array determining to run specific CounterFactual scenarios or not                             %
%       MachineSetting - structure containing parameters to control parcluster                                        %
%                                                                                                                     %
%   Main output files:                                                                                                %
%       Output_MCMC - a file containing MCMC settings and outcomes                                                    %
%       Posterior - a table containing the potseriors for fitted parameters and corresponding likelihood              %
%       Fitted - matrices containing key outputs (e.g. cases, new infections, deaths) in data period                  %
%       ProjectionICs - a table containing initial conditions for forcasting                                          %
%       Projection - matrices containing key outputs (e.g. cases, new infections, deaths) in forcasting period        %
%       Elimination - matrices containing years and probabilities of EPHP and EOT under different strategies          %
%       ReactInfo - a table containing key inputs (e.g. year and initial conditions) of reactive interventions        %
%                                                                                                                     %
%   Note: hosts are (1) low-risk, random participants                                                                 %
%                   (2) high-risk, random participants                                                                %
%                   (3) low-risk, non-participants                                                                    %
%                   (4) high-risk, non-participants                                                                   %
%                   (5) reservoir animals                                                                             %
%                   (6) non-reservoir animals, no dynamics and is ignored                                             %
%                                                                                                                     %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Run(Cloc, Lv1loc, Lv2loc, Lv3loc, Model, EndCaseStr, EndScrStr, ParaStr,...
    StratDefStr, MinimumData, RunMCMC, MCMCOptions, RunPostProcessor, RunEvidence, CreateEnsemblePosterior,...
    RunEnsProjection, RunProjection, StratMin, RunSamples, RunStochasticRealisations, ...
    RunReactive, RunCFS, MachineSetting, StochasticModelOptions)

    RunInfo = RunInformation(Cloc, Lv1loc, Lv2loc, Lv3loc,...
        Model, EndCaseStr, EndScrStr, ParaStr, StratDefStr,...
        RunMCMC, MCMCOptions, RunProjection, CreateEnsemblePosterior, RunEnsProjection,...
        RunSamples, RunStochasticRealisations, RunReactive, RunCFS, StratMin, StochasticModelOptions);

    DATA = load(RunInfo.DataPath);
    % Test for presence of data on parasitology (ACTIVEP) and serology (ACTIVES),
    % if absent create dummy (all zeros) matrices
    if ~isfield(DATA, 'ACTIVEP')
        DATA.ACTIVEP = zeros(size(DATA.ACTIVE1));
    end
    if ~isfield(DATA, 'ACTIVES')
        DATA.ACTIVES = zeros(size(DATA.ACTIVE1));
    end

    PARAS = load(RunInfo.ParasFile);
    % with the introduction of Dirichlet priors, PARAS.FittedParameters.Initial must
    % be a cell array (to allow for multiple initial values for the simplex variable)
    if strcmp(class(PARAS.FittedParameters.Initial),'double')
        PARAS.FittedParameters.Initial = num2cell(PARAS.FittedParameters.Initial);
        fprintf('INFO: %s FittedParameters.Initial converted to cell array\n', RunInfo.ParasFile);
    end
    % If Strategy.LabDetectsAsymp is present, rename it to
    % RelativeSensLabAsymp
    if any(strcmp(PARAS.Strategy.Properties.VariableNames,'LabDetectsAsymp'))
        PARAS.Strategy.Properties.VariableNames{strcmp(PARAS.Strategy.Properties.VariableNames,'LabDetectsAsymp')} = 'RelativeSensLabAsymp';
        fprintf('\nINFO: %s Strategy.LabDetectsAsymp renamed to RelativeSensLabAsymp\n\n', RunInfo.ParasFile);
    end
    % If PARAS.Strategy.TTyear is present, rename it to STyear
    if any(strcmp(PARAS.Strategy.Properties.VariableNames,'TTyear'))
        PARAS.Strategy.Properties.VariableNames{strcmp(PARAS.Strategy.Properties.VariableNames,'TTyear')} = 'STyear';
        fprintf('\nINFO: %s Strategy.TTyear renamed to STyear\n\n', RunInfo.ParasFile);
    end
    % if neither Strategy.LabDetectsAsymp nor Strategy.RelativeSensLabAsymp
    % are present, add RelativeSensLabAsymp
    if ~any(strcmp(PARAS.Strategy.Properties.VariableNames,'LabDetectsAsymp')) ...
            & ~any(strcmp(PARAS.Strategy.Properties.VariableNames,'RelativeSensLabAsymp'))
        PARAS.Strategy.RelativeSensLabAsymp = 0;
        fprintf('\nINFO: %s Strategy.RelativeSensLabAsymp added (0 value)\n\n', RunInfo.ParasFile);
    end
    % Default value for the Probability that a case is parasitological
    if ~any(strcmp(PARAS.FixedParameters.Properties.VariableNames,'ProbPpos'))
        PARAS.FixedParameters.('ProbPpos') = ones(height(PARAS.FixedParameters),1)*0.922;
        fprintf('\nINFO: %s default value for parasitological case probability added (0.922 value)\n\n', RunInfo.ParasFile);
    end

    % back up parameters file to output directory
    copyfile(RunInfo.ParasFile, RunInfo.OutputParasPath);

    %%% Parameters for current location
    % FittedParameters for current location...
    locFittedPar = cell2table(cell(0,width(PARAS.FittedParameters)),'VariableNames',PARAS.FittedParameters.Properties.VariableNames);
    % work from most-local to least-local area name
    for i = 1:length(RunInfo.names)
        % Keep line if 1) Location matches current level, and
        %              2) parameter hasn't been matched at a more local level.
        choose = (strcmp(PARAS.FittedParameters.Location, RunInfo.names{i}) .* ...
                  ~ismember(PARAS.FittedParameters.Notation, char(locFittedPar.Notation))) == 1;
        locFittedPar = [locFittedPar; PARAS.FittedParameters(choose,:)];
    end
    locFittedPar = locFittedPar(:,~strcmp(locFittedPar.Properties.VariableNames,'Location')); % drop location
    locFittedPar = [locFittedPar(~startsWith(locFittedPar.Notation,'active_neg_'),:);...                       % if fitting neg active tests,
                    sortrows(locFittedPar(startsWith(locFittedPar.Notation,'active_neg_'),:), 'Notation')];    % put that chunk, sorted, last.

    % FixedParameters for current location...
    x = 0;
    a = 0;
    while x == 0
        a = a + 1;
        x = strcmp(PARAS.FixedParameters.Location, RunInfo.names{a});
    end
    locFixedPar = PARAS.FixedParameters(strcmp(PARAS.FixedParameters.Location, RunInfo.names{a}), ...
                                  ~strcmp(PARAS.FixedParameters.Properties.VariableNames,'Location'));

    % InterventionParameters for current location
    x = 0;
    a = 0;
    while x == 0
        a = a + 1;
        x = contains(PARAS.InterventionParameters.Location, RunInfo.names{a});
    end
    locIntPar = PARAS.InterventionParameters(strcmp(PARAS.InterventionParameters.Location, RunInfo.names{a}), ...
                                       ~strcmp(PARAS.InterventionParameters.Properties.VariableNames,'Location'));
    IntrpParas.PPSstart = locIntPar.PPSstart;
    IntrpParas.PPSend = locIntPar.PPSend;
    IntrpParas.NoPSstart = locIntPar.NoPSstart;
    IntrpParas.NoPSend = locIntPar.NoPSend;
    if ~ismember('PPSlevel', locIntPar.Properties.VariableNames)
        locIntPar.('PPSlevel') = 'PreCATT';
        warning('PPSlevel missing from InterventionParameters, defaulted to PreCATT')
    end
    if strcmp(locIntPar.PPSlevel, 'PostCATT') && ...
            ((locFittedPar.Initial{strcmp(locFittedPar.Notation, 'eta_H_amp')} == 0 && locFittedPar.Initial{strcmp(locFittedPar.Notation, 'gamma_H_amp')} == 0) || locFittedPar.Initial{strcmp(locFittedPar.Notation, 'd_steep')} == 0)
        warning('PPS = PostCATT in InterventionParameters has no effect because there is no PS improvement after 2000')
    end % if recieving "Brace indexing is not supported for variables of this type.", please update the Paras file to the new format

    
    %%% Data
    location = RunInfo.locationIdx;
    % Overwrite SCREENED by NaN when its prevalence is too high
    % ***this next line might be causing issues when the number of cases is
    %    low but the weighted mean AS is high***
    %DATA.SCREENED(location, (DATA.ACTIVE1(location, :)+ DATA.ACTIVE2(location, :)+ DATA.ACTIVENa(location, :)) ./ DATA.SCREENED(location, :)> 0.05) = NaN;

    % Are there NaN in SCREENING ===> imputation of number of neg AS tests
    unk_scr = isnan(DATA.SCREENED(location,:));
    n_unk_scr = sum(unk_scr);
    if n_unk_scr > 0
        unk_scr_years = DATA.YEAR(unk_scr);
        for i=1:n_unk_scr
            to_add.Notation = ['active_neg_', num2str(unk_scr_years(i))];
            to_add.Model = 'All';
            to_add.Initial = 5000;
            to_add.Lower = 0;
            to_add.Upper = Inf;
            to_add.Distribution = 'Geometric';
            scrYears = ~isnan(DATA.SCREENED(location,:)) & DATA.SCREENED(location,:) ~= 0;
            %WtMeanAS = DATA.SCREENED(location,scrYears) * (1./abs(DATA.YEAR(scrYears)-unk_scr_years(i))') / sum(1./abs(DATA.YEAR(scrYears)-unk_scr_years(i)));
            WtMeanAS = DATA.SCREENED(location,scrYears) * exp(-abs(DATA.YEAR(scrYears)-unk_scr_years(i))') / sum(exp(-abs(DATA.YEAR(scrYears)-unk_scr_years(i))));
            %WtMeanAS = mean(DATA.SCREENED(location,scrYears));
            lambda=1.0/(1.0+WtMeanAS);
            to_add.Parameters = lambda;
            to_add.Initial_sigma = 0;
            to_add.Last_year = 0;
            locFittedPar = [locFittedPar; struct2table(to_add, 'AsArray', true)];
        end
    end

    % Find parameters for negative active tests...
    work = startsWith(locFittedPar.Notation,'active_neg_') & ~strcmp(locFittedPar.Distribution, 'Delta');
    ActiveNeg = struct('Fitting', sum(work));
    if ActiveNeg.Fitting > 0
        ActiveNeg.Notation = table2cell(locFittedPar(work,'Notation'));
        % ...convert name to year of interest...
        ActiveNeg.Year     = str2num(cell2mat(erase(table2cell(locFittedPar(work,'Notation')), 'active_neg_')));
        % ...and index of year of interest
        [work, ActiveNeg.YearIdx] = ismember(ActiveNeg.Year, DATA.YEAR);
        % ...ensure any present-but-unacceptable number screened is not counted as a true record
        DATA.SCREENED(location,ActiveNeg.YearIdx) = 0;
    end
    clear work;

    %%% RC 20240510 initialise PopAtRisk so that MCMC doesn't crash
    PopAtRisk1 = 0;
    PopAtRisk2 = 0;
    PopVillage = 0;

    %%% Strategy and Reactive
    NumStrat = 1;
    NumReact = 0;
    % Only need the StratDef*.mat contents if going beyond the fitting stage
    if RunProjection ~= 0 || RunEnsProjection ~= 0 || RunReactive ~= 0

       STRAT = load(RunInfo.StratDefFile);
       % back up StratDef file to output directory
       copyfile(RunInfo.StratDefFile, RunInfo.OutputStratDefPath); % save a copy to Result directory
       % Update Strategy to include RelativeSensLabAsymp
       % If Strategy.LabDetectsAsymp is present, rename it to
       % RelativeSensLabAsymp
       if any(strcmp(STRAT.Strategy.Properties.VariableNames,'LabDetectsAsymp'))
           STRAT.Strategy.Properties.VariableNames{strcmp(STRAT.Strategy.Properties.VariableNames,'LabDetectsAsymp')} = 'RelativeSensLabAsymp';
           fprintf('\nINFO: %s Strategy.LabDetectsAsymp renamed to RelativeSensLabAsymp\n\n', RunInfo.StratDefFile);
       end
       % if neither Strategy.LabDetectsAsymp nor Strategy.RelativeSensLabAsymp
       % are present, add RelativeSensLabAsymp
       if ~any(strcmp(STRAT.Strategy.Properties.VariableNames,'LabDetectsAsymp')) ...
               & ~any(strcmp(STRAT.Strategy.Properties.VariableNames,'RelativeSensLabAsymp'))
           STRAT.Strategy.RelativeSensLabAsymp = zeros(size(STRAT.Strategy,1),1);
           fprintf('\nINFO: %s Strategy.RelativeSensLabAsymp added (0 value)\n\n   ...NOTE- if you have S&T this will not be right!\n', RunInfo.StratDefFile);
       end
       % If StratDef still contains TTyear, rename it to STyear
       if any(strcmp(STRAT.Strategy.Properties.VariableNames,'TTyear'))
           STRAT.Strategy.Properties.VariableNames{strcmp(STRAT.Strategy.Properties.VariableNames,'TTyear')} = 'STyear';
           fprintf('\nINFO: %s Strategy.TTyear renamed to STyear\n\n', RunInfo.StratDefFile);
       end
       % If StratDef still does not contain STincrease, inititalise to 0
       if ~any(strcmp(STRAT.Strategy.Properties.VariableNames,'STincrease'))
           STRAT.Strategy.STincrease = zeros(size(STRAT.Strategy,1),1);
           fprintf('\nINFO: %s Strategy.STincrease added (0 value)\n\n', RunInfo.StratDefFile);
       end
       % if RunInfo.RunReactive ~= 0
           % If StratDef ReactiveParameters does not contain Strat, inititalise to 'All'
           if ~any(strcmp(STRAT.ReactiveParameters.Properties.VariableNames,'Strat'))
               STRAT.ReactiveParameters.Strat(:) = {'All'};
               fprintf("\nINFO: %s ReactiveParameters.Strat added ('All' value)\n\n", RunInfo.StratDefFile);
           end
           % If StratDef ReactiveParameters does not contain RVCtiming, inititalise to [1,0]
           if ~any(strcmp(STRAT.ReactiveParameters.Properties.VariableNames,'RVCtiming'))
               STRAT.ReactiveParameters.RVCtiming(:) = {[1,0]};
               fprintf("\nINFO: %s ReactiveParameters.RVCtiming added ([1,0] value)\n\n", RunInfo.StratDefFile);
           end
           % If StratDef ReactiveParameters does not contain CaseTypeTriggerRVC, inititalise to 'both'
           if ~any(strcmp(STRAT.ReactiveParameters.Properties.VariableNames,'CaseTypeTriggerRVC'))
               STRAT.ReactiveParameters.CaseTypeTriggerRVC(:) = {'both'};
               fprintf("\nINFO: %s ReactiveParameters.CaseTypeTriggerRVC added ('both' value)\n\n", RunInfo.StratDefFile);
           end
           % If StratDef ReactiveParameters does not contain MultiOS, inititalise to 'N'
           if ~any(strcmp(STRAT.ReactiveParameters.Properties.VariableNames,'MultiOS'))
               STRAT.ReactiveParameters.MultiOS(:) = {'N'};
               fprintf("\nINFO: %s ReactiveParameters.MultiOS added ('N' value)\n\n", RunInfo.StratDefFile);
           end
       % end
       % If StratDef Strategy does not contain PSchange, default to 0 (no change)
       if ~any(strcmp(STRAT.Strategy.Properties.VariableNames,'PSchange'))
           STRAT.Strategy.PSchange(:) = 0;
           fprintf("\nINFO: %s Strategy.PSchange added (0 --> PS will not be changed)\n\n", RunInfo.StratDefFile);
       end
       % If StratDef Strategy does not contain PSchangeYear, default to 0 (no change)
       if ~any(strcmp(STRAT.Strategy.Properties.VariableNames,'PSchangeYear'))
           STRAT.Strategy.PSchangeYear(:) = 0;
           fprintf("\nINFO: %s Strategy.PSchangeYear added (0 --> changes to PS change will not happen)\n\n", RunInfo.StratDefFile);
       end

        % Strategy for current location
        locStrategy = cell2table(cell(0,width(STRAT.Strategy)),'VariableNames',STRAT.Strategy.Properties.VariableNames);
        %last5cases = sum(DATA.ACTIVE1(location, end-4 : end) + DATA.ACTIVE2(location, end-4 : end) + DATA.ACTIVENa(location, end-4 : end) + DATA.PASSIVE1(location, end-4 : end) + DATA.PASSIVE2(location, end-4 : end) + DATA.PASSIVENa(location, end-4 : end));
        %risk = last5cases > 0;
        if ~ismember('AtRisk', fieldnames(DATA))
            %STRAT.Strategy = STRAT.Strategy(~contains(STRAT.Strategy.Properties.RowNames, '_ES'), :);
            PopAtRisk1 = 0;
            PopAtRisk2 = 0;
            PopVillage = 0;
        elseif DATA.AtRisk(location) == 1 % AtRiskWithoutPopSize
%             if DATA.PopAtRisk1(location) + DATA.PopAtRisk2(location) > 0
%                 STRAT.Strategy = STRAT.Strategy(ismember(STRAT.Strategy.Category, {'All', 'AtRisk'}), :);
%                 STRAT.ReactiveParameters = STRAT.ReactiveParameters(ismember(STRAT.ReactiveParameters.Category, {'All', 'AtRisk'}), :);
%             else
%                 STRAT.Strategy = STRAT.Strategy(ismember(STRAT.Strategy.Category, {'All', 'AtRiskWithoutPopSize'}), :);
%                 STRAT.ReactiveParameters = STRAT.ReactiveParameters(ismember(STRAT.ReactiveParameters.Category, {'All', 'AtRiskWithoutPopSize'}), :); % Need more thoughts on this
%             end
            if isfield(DATA, 'ASparticipation')
                PopAtRisk1 = round(DATA.PopAtRisk1(location) * DATA.ASparticipation(location));
                PopAtRisk2 = round(DATA.PopAtRisk2(location) * DATA.ASparticipation(location));
                PopVillage = round(DATA.PopVillage(location) * DATA.ASparticipation(location));
            else % assume 100% participation if not specified
                PopAtRisk1 = DATA.PopAtRisk1(location);
                PopAtRisk2 = DATA.PopAtRisk2(location);
                PopVillage = DATA.PopVillage(location);
            end
            if DATA.PopAtRisk1(location) + DATA.PopAtRisk2(location) == 0
                disp('No at-risk pop')
                return;
            end
%         else
%             STRAT.Strategy = STRAT.Strategy(contains(STRAT.Strategy.Properties.RowNames, '_ES'), :);
%             STRAT.ReactiveParameters = [STRAT.ReactiveParameters(1, :); STRAT.ReactiveParameters(contains(STRAT.ReactiveParameters.Properties.RowNames, '_ES'), :)];
%             STRAT.ReactiveParameters.Properties.RowNames = extractBefore(strcat(STRAT.ReactiveParameters.Properties.RowNames,'_'),'_'); % Needed?
%             return; % No simulation for historical health zones
        end % Acozi % Using WHO data
        SplitRowNames = extractBefore(strcat(STRAT.Strategy.Properties.RowNames,'_'),'_');

        % work from most-local to least-local area name
        for i = 1:length(RunInfo.names)
            % Keep line if 1) Location matches current level, and
            %              2) parameter hasn't been matched at a more local level.
            choose = (contains(STRAT.Strategy.Location, RunInfo.names{i}) .* ...   % Acozi
                      ~ismember(SplitRowNames, locStrategy.Properties.RowNames)) == 1;
            StratToKeep = STRAT.Strategy(choose,:);
            StratToKeep.Properties.RowNames = SplitRowNames(choose);
            locStrategy = [locStrategy; StratToKeep];
        end % MultiLocInStrat
        locStrategy = locStrategy(:,~ismember(locStrategy.Properties.VariableNames, {'Location', 'Category'})); % drop location & category
        %locStrategy = sortrows(locStrategy,'RowNames');
        [~, idx] = sort(str2double(extractAfter(locStrategy.Properties.RowNames, 'Strat'))); % Acozi
        locStrategy = locStrategy(idx, :); % Acozi
        NumStrat = size(locStrategy,1) - StratMin;


        % Add defult years
        for s = 1 : NumStrat
            % adjusting AS
            if length(locStrategy.NewASyear{s + StratMin}) == 0
                locStrategy.NewASyear{s + StratMin} = max([DATA.YEAR DATA.GapYear]) + 1;
            elseif locStrategy.NewASyear{s + StratMin}(1) > max([DATA.YEAR DATA.GapYear]) + 1
                if length(split(locStrategy.NewASnum{s + StratMin}, '_')) == length(locStrategy.NewASyear{s + StratMin})
                    locStrategy.NewASnum{s + StratMin} = append('mean_', locStrategy.NewASnum{s + StratMin});
                    locStrategy.NewASstrat{s + StratMin} = append('traditional_', locStrategy.NewASstrat{s + StratMin});
                    warning('Traditional MeanAS is assumed from the beginning of the projections.')
                end
                locStrategy.NewASyear{s + StratMin} = [max([DATA.YEAR DATA.GapYear]) + 1 locStrategy.NewASyear{s + StratMin}];
            else
                if length(split(locStrategy.NewASnum{s + StratMin}, '_')) ~= length(locStrategy.NewASyear{s + StratMin})
                    error('Missing AS num and strat from the beginning of the projections.')
                end
                locStrategy.NewASyear{s + StratMin}(1) = max([DATA.YEAR DATA.GapYear]) + 1;
            end
        end

        % TODO Sam 20260521: Re-add removal of identical strategies
        
        RowToRemove = []

        RowToRemove = unique(RowToRemove);
        locStrategy(RowToRemove,:) = [];
        NumStrat = NumStrat - sum(RowToRemove > StratMin);

        % ReactiveParameters for current location
    	locReactivePar = cell2table(cell(0,width(STRAT.ReactiveParameters)),'VariableNames',STRAT.ReactiveParameters.Properties.VariableNames);
        SplitRowNames = extractBefore(strcat(STRAT.ReactiveParameters.Properties.RowNames,'_'),'_');

        % work from most-local to least-local area name
        for i = 1:length(RunInfo.names)
            % Keep line if 1) Location matches current level, and
            %              2) parameter hasn't been matched at a more local level.
            choose = (contains(STRAT.ReactiveParameters.Location, RunInfo.names{i}) .* ...
                      ~ismember(SplitRowNames, locReactivePar.Properties.RowNames)) == 1;
            ReactToKeep = STRAT.ReactiveParameters(choose,:);
            ReactToKeep.Properties.RowNames = SplitRowNames(choose);
            locReactivePar = [locReactivePar; ReactToKeep];
        end % MultiLocInStrat

        locReactivePar = locReactivePar(:,~ismember(locReactivePar.Properties.VariableNames, {'Location', 'Category'})); % drop location & category
        locReactivePar = sortrows(locReactivePar,'RowNames');

        NumReact = size(unique(strtok(locReactivePar.Properties.RowNames, '[')), 1) - 1; % MultiStratInReact
        for row = 2 : size(locReactivePar, 1)
            % Earliest Ryear year is either the first ('Yg5AS' = 'strict' or 'N') or the second ('Y5AS' = 'flexible') year in the projection period
            if RunStochasticRealisations == 0 && strcmp(locReactivePar{row, 'Y5AS'}, 'flexible') % FlexiY5 % WHO4or5
                locReactivePar{row, 'Ryear'} = max([DATA.YEAR+2 DATA.GapYear+2 locReactivePar{row, 'Ryear'}]);
                warning('Deterministic code only: The earliest possible cessation year is the second year in projection period because of Y5AS = flexible.')
            else
                locReactivePar{row, 'Ryear'} = max([DATA.YEAR+1 DATA.GapYear+1 locReactivePar{row, 'Ryear'}]);
            end
        end

        % MultiOS but no oneoff screening
        if sum(strcmp(locReactivePar.MultiOS, 'Y') .* (strcmp(locReactivePar.OneoffASnum, 'off') + strcmp(locReactivePar.OneoffASnum, '0%'))) > 0
            warning('Deterministic code only: Modify ReactiveParameters.OneoffASnum if multiple smaller scale oneoff screenings are desired in some reactive strategies.')
        end
    else
        STRAT.Strategy = PARAS.Strategy;
        locStrategy = PARAS.Strategy;
    end


    if not(isfolder(RunInfo.Dir))
        mkdir(RunInfo.Dir);
    end
    do_not_run = 0;
    no_run_msg = {'No Transmission', ...
                  'No Data', ...
                  'No Detections', ...
                  ['Data < ', num2str(MinimumData)], ...
                  'Errors in Data'};
    %%% Skip simulating locations if
    % (1) there's no local transmission (based on information from national programme)
    if do_not_run == 0 && DATA.Transmission(location) == 0
        do_not_run = 1;
    end

    % (2) there's no data at all (no Active Screening and no Passive Detection)
    if do_not_run == 0 && sum(DATA.SCREENED(location,:)+DATA.PASSIVE1(location,:)+DATA.PASSIVE2(location,:)+DATA.PASSIVENa(location,:)) == 0 % NaNs will return sum ~= 0 % DATA.Present(location) == 0
        do_not_run = 2;
    end

    % (3) there's no detection at all (no Active and Passive Detections in the past)
    if do_not_run == 0 && sum(DATA.ACTIVE1(location,:)+DATA.ACTIVE2(location,:)+DATA.ACTIVENa(location,:)+DATA.PASSIVE1(location,:)+DATA.PASSIVE2(location,:)+DATA.PASSIVENa(location,:)) == 0
        do_not_run = 3;
    end

    % (4) data quality is poor (the total number of data in Active Scrrening and Passive Detection is less than minimum requirement)
    %     nb if SCREENED is NaN, it is because we are choosing to infer this value --> accept data point
    if do_not_run == 0 && sum(isnan(DATA.SCREENED(location,:)) | DATA.SCREENED(location, :) >= 20) + sum(DATA.PASSIVE1(location,:)+DATA.PASSIVE2(location,:)+DATA.PASSIVENa(location,:) ~= 0) < MinimumData
        do_not_run = 4;
    end

    % (5) there're errors in raw data (more cases than tested population)
    if ActiveNeg.Fitting == 0
        if do_not_run == 0 && sum(DATA.ACTIVE1(location,:)+DATA.ACTIVE2(location,:)+DATA.ACTIVENa(location,:) > DATA.SCREENED(location, :)) > 0
            do_not_run = 5;
        end
    else
        OnlyCols = ~ismember(1:size(DATA.SCREENED, 2), ActiveNeg.YearIdx);
        if do_not_run == 0 && sum(DATA.ACTIVE1(location,OnlyCols)+DATA.ACTIVE2(location,OnlyCols)+DATA.ACTIVENa(location,OnlyCols) > DATA.SCREENED(location, OnlyCols)) > 0
            do_not_run = 5;
        end
    end

    % if we aren't going to run the analysis for any of the above reasons:
    if do_not_run ~= 0
        for m = 1 : RunInfo.NumModel
            [Posterior, YEPHP, tLTE, YFiveYearsNoCases, tNRI, PEPHP, PLTE, PFiveYearsNoCases, PNRI, SampledYEPHP, SampledYFiveYearsNoCases, SampledPEPHP, SampledPFiveYearsNoCases, ActiveS, Active1, Active2, ActiveSFP, Active1FP, Active2FP, Passive1, Passive2, Deaths, PersonYrsS, PersonYrs1, PersonYrs2, AnimalYrs, NewInfH, NewInfA, Infection, SampledActiveS, SampledActive1, SampledActive2, SampledActiveSFP, SampledActive1FP, SampledActive2FP, SampledPassive1, SampledPassive2, SampledDeaths, RDTS, RDT1, RDT2, RDTFP, SampledRDTS, SampledRDT1, SampledRDT2, SampledRDTFP, ReactInfo] = deal(no_run_msg{do_not_run});
            save(RunInfo.FitFilePath('Posterior'), 'Posterior');
            save(RunInfo.ProjFilePath('Fitted'), 'ActiveS', 'Active1', 'Active2', 'ActiveSFP', 'Active1FP', 'Active2FP', 'Passive1', 'Passive2', 'Deaths', 'PersonYrsS', 'PersonYrs1', 'PersonYrs2', 'AnimalYrs', 'NewInfH', 'NewInfA', 'Infection',...
                                                                  'SampledActiveS', 'SampledActive1', 'SampledActive2', 'SampledActiveSFP', 'SampledActive1FP', 'SampledActive2FP', 'SampledPassive1', 'SampledPassive2', 'SampledDeaths');
            save(RunInfo.ProjFilePath('ReactInfo'), 'ReactInfo');

            for r = 0 : NumReact
                save(RunInfo.ProjFilePathR('Elimination', r), 'YEPHP', 'tLTE', 'YFiveYearsNoCases', 'tNRI', 'SampledYEPHP', 'SampledYFiveYearsNoCases', 'PEPHP', 'PLTE', 'PFiveYearsNoCases', 'PNRI', 'SampledPEPHP', 'SampledPFiveYearsNoCases');
                for s = 1 : NumStrat
                    save(RunInfo.ProjFilePathSR('Projection', s + StratMin - 1, r), 'ActiveS', 'Active1', 'Active2', 'ActiveSFP', 'Active1FP', 'Active2FP', 'Passive1', 'Passive2', 'Deaths', 'PersonYrsS', 'PersonYrs1', 'PersonYrs2', 'AnimalYrs', 'NewInfH', 'NewInfA', 'Infection', ...
                                                                                  'SampledActiveS', 'SampledActive1', 'SampledActive2', 'SampledActiveSFP', 'SampledActive1FP', 'SampledActive2FP', 'SampledPassive1', 'SampledPassive2', 'SampledDeaths', ...
                                                                                  'RDTS', 'RDT1', 'RDT2', 'RDTFP', 'SampledRDTS', 'SampledRDT1', 'SampledRDT2', 'SampledRDTFP');
                end
            end
        end
        return;
    end

    %%% Detect year of earliest intervention activity...
    screening_indexes = find(DATA.SCREENED(location,:) > 20);
    active_indexes = find(DATA.ACTIVE1(location,:)+DATA.ACTIVE2(location,:)+DATA.ACTIVENa(location,:) > 0);
    passive_indexes = find(DATA.PASSIVE1(location,:)+DATA.PASSIVE2(location,:)+DATA.PASSIVENa(location,:) > 0);
    earliest_int_index = min([screening_indexes, active_indexes, passive_indexes]);
    earliest_int_year = DATA.YEAR(earliest_int_index);
    %%% ...and use it to set ScreeningBeforeData such that interventions
    %%% start in the first year with data, with no pre-data activity, for
    %%% locations without data in DATA.YEAR(1)
    if earliest_int_year ~= DATA.YEAR(1)
        locIntPar.ScreeningBeforeData = DATA.YEAR(1)-earliest_int_year;
        % set lowest year for d_change to be first year of interventions
        % (nb this will "squeeze" the d_change prior a bit leaving the same
        %  proportional distance into the parameter space)
        if ~strcmp(locFittedPar.Distribution(strcmp(locFittedPar.Notation, 'd_change')), 'Delta')
            old_initial = locFittedPar.Initial{strcmp(locFittedPar.Notation, 'd_change')};
            old_lower = locFittedPar.Lower(strcmp(locFittedPar.Notation, 'd_change'));
            old_upper = locFittedPar.Upper(strcmp(locFittedPar.Notation, 'd_change'));
            new_initial = earliest_int_year + (old_upper-earliest_int_year) * (old_initial-old_lower)/(old_upper-old_initial);
            locFittedPar.Initial{strcmp(locFittedPar.Notation, 'd_change')} = new_initial;
            locFittedPar.Lower(strcmp(locFittedPar.Notation, 'd_change')) = earliest_int_year;
        end
    end

    %%% Data processing
    N_H = DATA.PopSize(location);
    PopGrowth = DATA.PopGrowthRate(location);
    if length(DATA.PopSizeYear) == 1 
        PopSizeYear = DATA.PopSizeYear;
    else
        PopSizeYear = DATA.PopSizeYear(location);
    end
    MeanPeopleScreened = round(mean(DATA.SCREENED(location, end-4 : end))); % mean of last 5 years
    MaxPeopleScreened = max(DATA.SCREENED(location,:)); % max of all period
    IntensifiedPeopleScreened = max([round(0.3 * N_H * PopGrowth ^ (DATA.YEAR(end - 2) - PopSizeYear)) MaxPeopleScreened]); % Ron
    MinPeopleScreened = min([DATA.SCREENED(location, end), MeanPeopleScreened]); % min of the last year and the mean, used in GAMBIT %GAMBIT
    %ModelYears = double(DATA.YEAR(1)- PARAS.InterventionParameters.ScreeningBeforeData(Irow) - 1) : double(DATA.YEAR(1)-1); % simulation years
    if locIntPar.ScreeningBeforeData >= 0
        ModelYears = double(DATA.YEAR(1)- locIntPar.ScreeningBeforeData) : double(DATA.YEAR(1)-1); % pre-data simulation years
        for i = 1:length(DATA.YEAR)
            %ModelYears(i+PARAS.InterventionParameters.ScreeningBeforeData(Irow)+1) =  DATA.YEAR(i);
            ModelYears(i+locIntPar.ScreeningBeforeData) =  DATA.YEAR(i);
        end
    else
        ModelYears = DATA.YEAR((1-locIntPar.ScreeningBeforeData):length(DATA.YEAR));
    end % Isangi

    %ScaledPeopleScreened = [0 DATA.SCREENED(location,1) * ones(1, PARAS.InterventionParameters.ScreeningBeforeData(Irow)) DATA.SCREENED(location,:)] .* (PARAS.InterventionParameters.PopGrowth(Irow) .^ double(PopSizeYear - ModelYears));
    ActivePosTests = DATA.ACTIVE1(location,:) + DATA.ACTIVE2(location,:) + DATA.ACTIVENa(location,:);
    ActiveNegTests = max(DATA.SCREENED(location,:) - ActivePosTests, 0);
    %if ismember('PropRDT',DATA)
    if isfield(DATA,'PropRDT')
        PropRDT = DATA.PropRDT(location);
    else
        warning("PropRDT is missing from data. SensRDT and SpecRDT will be used (regardless of whether RDT or CATT is really being used). SensCATT and SpecCATT will be *ignored*.")
        PropRDT = 1;
        Paras.SensCATT = 0;
        paras.SpecCATT = 0;
    end
    if ActiveNeg.Fitting ~= 0
        ActiveNeg.ObservedCases = ActivePosTests(ActiveNeg.YearIdx);
        ActiveNegTests(ActiveNeg.YearIdx) = locFittedPar.Initial{startsWith(locFittedPar.Notation,'active_neg_') & ~strcmp(locFittedPar.Distribution, 'Delta')};
    end
    ScreeningInfo = GetScaledScreening(ActivePosTests + ActiveNegTests, ModelYears,...
                                       locIntPar.ScreeningBeforeData,...
                                       locIntPar.ScreeningCapacity,...
                                       PopGrowth, N_H, PopSizeYear, IntrpParas);

    Data = struct('Years', DATA.YEAR, 'N_H', N_H, 'PopSizeYear', PopSizeYear, 'PopGrowth', PopGrowth, 'PopAtRisk1', PopAtRisk1, 'PopAtRisk2', PopAtRisk2, 'GapYear', DATA.GapYear, 'ModelYears', ModelYears,...
                  'ModelScreeningTime', ScreeningInfo.ModelScreeningTime, 'ModelScreeningFreq', ScreeningInfo.ModelScreeningFreq, 'ModelPeopleScreened', ScreeningInfo.ModelPeopleScreened,...
                  'PeopleScreened', DATA.SCREENED(location,:), 'MeanPeopleScreened', MeanPeopleScreened, 'MaxPeopleScreened', MaxPeopleScreened, 'IntensifiedPeopleScreened', IntensifiedPeopleScreened, 'PopVillage', PopVillage, 'MinPeopleScreened', MinPeopleScreened,... %GAMBIT
                  'ActiveD1',DATA.ACTIVE1(location,:),'ActiveD2', DATA.ACTIVE2(location,:),'ActiveDNa', DATA.ACTIVENa(location,:),...
                  'ActiveDP', DATA.ACTIVEP(location,:), 'ActiveDS', DATA.ACTIVES(location,:), ...
                  'PassiveD1',DATA.PASSIVE1(location,:), 'PassiveD2',DATA.PASSIVE2(location,:),'PassiveDNa', DATA.PASSIVENa(location,:),...
                  'ActivePos', ActivePosTests, 'ActiveNeg', ActiveNegTests, 'PropRDT', PropRDT); % input data for main functions

%     Wrapper = struct('Cloc', Cloc, 'Lv1loc', Lv1loc, 'Lv2loc', Lv2loc, 'Lv3loc', Lv3loc, 'DataStr', DataStr, 'ParaStr', ParaStr, 'MinimumData', MinimumData, ...
%                      'RunEnsProjection', RunEnsProjection, 'StratMin', StratMin, 'RunSamples', RunSamples, 'RunReactive', RunReactive);
%     Wrapper.RunCFS = RunCFS;

    if RunInfo.CreateEnsemblePosterior ~= 0
        RunInfo = EnsemblePosterior(locFittedPar, locFixedPar, locIntPar, RunInfo);
    end


    % if RunEnsProjection ~= 0
    %     %EnsembleInfo = EnsemblePosterior(Data, Model, RunEnsProjection, 'N');
    %     RunInfo = EnsemblePosterior(locFittedPar, locFixedPar, locIntPar, RunInfo);
    % end

    DataYears = DATA.YEAR;
    if RunInfo.RunEnsProjection ~= 0 % only ensemble model
        m1 = RunInfo.EnsModelIdx;
        m2 = RunInfo.EnsModelIdx;
        Model = RunInfo.Model;
    else % loop over individual models
        m1 = 1;
        m2 = RunInfo.NumModel;
    end
    for m = m1 : m2
        RunInfo.currentModelIdx = m;
        DATA.YEAR = DataYears;
        M = Model{m};
        %if startsWith(M, 'Ens')
        %    M0 = 'Ens';
        %else
        %    M0 = 'ens'; % contains is case sensitive
        %end
        % FittedParameters for current model only
        %%% Parameter reorganisation - all parameters
        if ~startsWith(M,'Ens')
            % individual model
            FittedAll = locFittedPar(contains(locFittedPar.Model, {'All', M}), {'Notation','Initial','Distribution','Lower','Upper'});
        else
            % Ensemble model
            FittedAll = locFittedPar(contains(locFittedPar.Model, ['All', RunInfo.Model(1:RunInfo.NumModel)]), {'Notation','Initial','Distribution','Lower','Upper'});
        end


        Paras = table2struct([locFixedPar, locIntPar]); % input parameters for main functions : fixed and interention
        % ...add fitted parameters
        VN = FittedAll.Notation(~strcmp(FittedAll.Distribution,'Dirichlet'));
        for j = 1:length(VN)
            Paras.(VN{j}) = FittedAll.Initial{find(strcmp(FittedAll.Notation,VN{j}))};
        end
        if any(strcmp(FittedAll.Notation, 'k')) % Spread vector k into k1...k4
            for j = 1:4
                kpos=find(strcmp(FittedAll.Notation,'k'));
                Paras.(['k',num2str(j)]) = FittedAll.Initial{kpos(end)}(j);
            end
            %Paras = rmfield(Paras, 'k');
        end
        % No change in eta_H or gamma_H if d_change == 0
        Paras.eta_H_amp = Paras.eta_H_amp * (Paras.d_change ~=  0);     % set eta_H_amp   = 0 if d_change = 0
        Paras.gamma_H_amp = Paras.gamma_H_amp * (Paras.d_change ~=  0); % set gamma_H_amp = 0 if d_change = 0
        Paras.alpha0 = Paras.alpha;
        % Final year in which the active screening specifity can be lower
        % (eg for MSF screenings)
        %Paras.Last_year = locFittedPar.Last_year(strcmp(locFittedPar.Notation, 'b_specificity'));
        Paras.Last_year = locFittedPar.Last_year(strcmp(locFittedPar.Notation, 'specificityMSF'));
        Paras.ActiveNeg = ActiveNeg;

        % Test for presence of z parameter, if missing set to 1
        if ~isfield(Paras, 'z')
            Paras.z = 1;
        end

        % variable VC levels addition
        % Kat added extra VC fitted paras
        %Look for if a file exists with the full fitted VC details
        if (DATA.HistoricalVCpresent(location))
            if isfile(RunInfo.VCDataPath)
                DATAVC = load(RunInfo.VCDataPath);
                length_real_VC_data = length(DATAVC.DeploymentTimes);
                length_gap_VC_data = length(DATAVC.GapDeploymentTimes);
                for field = ["DeploymentTimes", "TotalTargetDies", "DeploymentAreaCoverages", "DeploymentInfectionCoverages"]
                    if length(DATAVC.(field)) ~= length_real_VC_data
                        error(append("DATAVC.",field," is not the right length. It should have one element for each deployment time"))
                    end
                    if length(DATAVC.(append("Gap",field))) ~= length_gap_VC_data
                        error(append("DATAVC.Gap",field," is not the right length. It should have one element for each gap deployment time"))
                    end
                    if height(DATAVC.(field)) ~= 1
                        error(append("DATAVC.",field," should be a row vector."))
                    end
                    if length(DATAVC.(append("Gap",field))) ~= length_gap_VC_data
                        error(append("DATAVC.Gap",field," should be a row vector."))
                    end
                end
                Paras.DeploymentTimes = [DATAVC.DeploymentTimes DATAVC.GapDeploymentTimes];
                Paras.TotalTargetDies = [DATAVC.TotalTargetDies DATAVC.GapTotalTargetDies];
                Paras.DeploymentAreaCoverages = [DATAVC.DeploymentAreaCoverages DATAVC.GapDeploymentAreaCoverages];
                Paras.DeploymentInfectionCoverages = [DATAVC.DeploymentInfectionCoverages DATAVC.GapDeploymentInfectionCoverages];
                Paras.VCGapDataCompleteUntil = DATAVC.GapDataCompleteUntil;
                for field = string(fieldnames(DATAVC.Paras))'
                    if isfield(Paras,field)
                        warning(append("Field Paras.",field," already exists, but is being overwritten by the value in VCData."))
                    end
                    Paras.(field) = DATAVC.Paras.(field);
                end

                %Check if there is any reinvasion of tsetse
                if isfield(DATAVC.Paras,'reinvasion_size') && isfield(DATAVC.Paras,'reinvasion_year')
                    Paras.reinvasion = 1;
                    Paras.reinvasion_size = DATAVC.Paras.reinvasion_size;
                    Paras.reinvasion_year = DATAVC.Paras.reinvasion_year;
                else
                    Paras.reinvasion = 0;
                end
            else
                error(append("Missing VC Data: No file found at ",RunInfo.VCDataPath))
            end
        else
            if isfile(RunInfo.VCDataPath)
                error(append("Unexpected VC Data: HistoricalVCpresent is false, but a VCData file was found at ",RunInfo.VCDataPath))
            else
                Paras.DeploymentTimes = [];
                Paras.TotalTargetDies = [];
                Paras.DeploymentAreaCoverages = [];
                Paras.DeploymentInfectionCoverages = [];
                Paras.reinvasion = 0;
            end
        end
        %
        % end of variable VC addition

        % What type of over-dispersion are we using?
        %  - this does not allow for using different over-dispersion definitions
        %    for active and passive (ie one kappa and one rho based)
        %  Create functions to generate rho for each year and screening type
        if all(isfield(Paras, {'kappa_act', 'kappa_pass'})) % kappa_based
            % create function to call with Paras (p) and the numbers of people screened (N)
            Paras.get_rho_act =  @(p, N) (p.kappa_act-1) ./ (N-1);
            % create function to call with Paras (p) and the population sizes (N)
            Paras.get_rho_pass =  @(p, N) (p.kappa_pass-1) ./ (N-1);
        elseif all(isfield(Paras, {'disp_act', 'disp_pass'})) % rho-based
            Paras.get_rho_act = @(p, N) repelem(p.disp_act, length(N));
            Paras.get_rho_pass = @(p, N) repelem(p.disp_pass, length(N));
        else
            error('Unable to identify over-dispersion type from Paras')
        end
        % end of over-dispersion function creation


        %%% Parameter reorganisation - fitted parameters, extra info for MCMC
        if ~startsWith(M,'Ens')
            % individual model
            FittedParas = locFittedPar(contains(locFittedPar.Model, {'All', M}) & ~contains(locFittedPar.Distribution, {'Delta', 'Constraint'}), {'Notation', 'Initial', 'Lower', 'Upper', 'Distribution', 'Parameters', 'Initial_sigma'});
        else
            % ensemble model
            FittedParas = locFittedPar(contains(locFittedPar.Model, ['All', RunInfo.Model(1:RunInfo.NumModel)]) & ~contains(locFittedPar.Distribution, {'Delta', 'Constraint'}), {'Notation', 'Initial', 'Lower', 'Upper', 'Distribution', 'Parameters', 'Initial_sigma'});
        end
        fitted_para_names = FittedParas.Notation';
        priorList = fitted_para_names;
        %FittedInitial = FittedParas.Initial';
        for i=1:length(fitted_para_names)
            FittedPrior.(fitted_para_names{i})={[FittedParas.Lower(i) FittedParas.Upper(i)], FittedParas.Distribution{i}, FittedParas.Parameters{i}};  %, FittedParas.Last_year{i}};
        end
        %Initial_sigma = FittedParas.Initial_sigma;

        % Dirichlet prior variables
        dir_idx = find(strcmp(FittedParas.Distribution,'Dirichlet'));
        DirFP = FittedParas(strcmp(FittedParas.Distribution,'Dirichlet'),:); % simplex (Dirichlet prior) variable subset of FittedParas
        FittedParas = FittedParas(~strcmp(FittedParas.Distribution,'Dirichlet'),:); % Other variables subset of FittedParas
        FittedParas.Initial = [FittedParas.Initial{1:end}]';
        fitted_para_names = FittedParas.Notation';
        if size(DirFP,1) ~= 0 % there is 1 or more variables with Dirichlet priors
            dir_vars = unique(DirFP.Notation); % in case there are multiple, loop through them
            for ii=1:length(dir_vars)
                dir_var = dir_vars{ii};
                iiDirFP = DirFP(strcmp(DirFP.Notation,dir_var),:); % limit to current Dirichlet variable
                ens_dir = zeros(size(iiDirFP.Initial{1})); % accumulate sub variables used in ensemble
                for i=1:size(iiDirFP,1)
                    dir_var = iiDirFP.Notation{i};
                    l = length(iiDirFP.Initial{i});
                    subvars = cell(l,1);
                    for j = 1:l
                        subvars{j} = [dir_var num2str(j)];
                    end
                    dir_paras = iiDirFP.Parameters{i};
                    fIdx = find(dir_paras ~= 0);
                    ens_dir(fIdx) = 1;
                    nFitted = length(fIdx);
                    % create FittedPrior entry for each fitted element of
                    % simplex - for boudary checking
                    for j = 1:(nFitted-1)
                        FittedPrior.(subvars{j}) = FittedPrior.(dir_var);
                    end
                    if ~RunInfo.EnsembleRun  % Not ensemble activity
                        FPbit = repmat(iiDirFP(i,:),nFitted-1,1);
                        FPbit.Notation = subvars(1:nFitted-1);
                        FPbit.Initial = iiDirFP.Initial{i}(fIdx(1:end-1))';
                        FittedParas = [FittedParas; FPbit];
                    end
                    % remove simplex name and add individual simplex element names:
                    %fitted_para_names = [fitted_para_names subvars(fIdx(1:(end-1)))];
                    FittedPrior.DirichletPrior.(dir_var) = struct(...
                        'SimplexName', dir_var, ...
                        'nVariables', l, ...               % max number of variables
                        'AllVariableNames', {subvars}, ...   % all combinations of variable names
                        'nFitted', nFitted, ...            % N variables fitted in this model
                        'FittedIdx', fIdx, ...        % index of variables within 1:nVariables
                        'FittedNames', {subvars(fIdx)}, ... % Names of fitted variables
                        'PriorParameters', dir_paras(fIdx), ... % relevant subset of prior parameters
                        'Constrained', subvars{fIdx(end)} ...
                        );
                    clear dir_paras fIdx nFitted subvars l dir_var;
                end
                if RunInfo.CreateEnsemblePosterior ~= 0 | ...
                        RunInfo.RunEnsProjection ~= 0
                    fIdx = find(ens_dir == 1);
                    nFitted = length(fIdx);
                    subvars = cell(length(fIdx),1);
                    for j = 1:nFitted
                        subvars{j} = ['k' num2str(fIdx(j))];
                    end
                    FPbit = repmat(iiDirFP(1,:),nFitted-1,1);
                    FPbit.Notation = subvars(1:nFitted-1);
                    FPbit.Initial = iiDirFP.Initial{i}(fIdx(1:end-1))';
                    FittedParas = [FittedParas; FPbit];
                end
            end
        end


        % Constrained parameters - simplex currently restricted to k1-k4
        CstrParas = FittedAll(contains(FittedAll.Distribution, 'Dirichlet'), {'Notation', 'Lower','Upper'});
        % Modify Notation to be last element of simplex
        if size(CstrParas,1) ~= 0
            CstrParas = unique(CstrParas);
            for j=1:size(CstrParas,1)
                jNot = CstrParas.Notation{j};
                CstrParas.Notation{j} = FittedPrior.DirichletPrior.(jNot).Constrained;
            end
        else
            % Constrained parameters under old scheme - Beta
            % distribution(s) and a constraint "prior"
            CstrParas = FittedAll(contains(FittedAll.Distribution, 'Constraint'), {'Notation', 'Lower','Upper'});
        end

        % Sort so that active_neg_* are back as the last rows
        FittedParas = [FittedParas(~startsWith(FittedParas.Notation,'active_neg_'),:);...                       % if fitting neg active tests,
                sortrows(FittedParas(startsWith(FittedParas.Notation,'active_neg_'),:), 'Notation')];    % put that chunk, sorted, last.
        % refresh fitted_para_names
        fitted_para_names = FittedParas.Notation';
        Paras.FittedNames = fitted_para_names;
        FittedInitial = zeros(1,length(fitted_para_names));
        Initial_sigma = zeros(length(fitted_para_names),1);
        for i = 1:length(fitted_para_names)
            idx = find(strcmp(FittedParas.Notation, fitted_para_names{i}));
            FittedInitial(i) = FittedParas.Initial(idx);
            Initial_sigma(i) = FittedParas.Initial_sigma(idx);
        end

        % If doing Bayesian sequential updating for M9, modify FittedPrior
        if RunInfo.M9seq && ~isempty(RunInfo.M9seqCSVfile)
            AsympPrior = load(RunInfo.FitFilePath('GMMprior'));
            for i = 1:AsympPrior.Nvar
                FittedPrior.(AsympPrior.ParameterNames{i})(2) = {'GMM'};
            end
            FittedPrior.Asymp = {[], 'GMM', []};
            FittedPrior.GMMprior = AsympPrior;
            % FittedPrior.PriorList = [fitted_para_names(~contains(fitted_para_names, FittedPrior.GMMprior.ParameterNames)), 'Asymp'];
            FittedPrior.PriorList = [priorList(~contains(fitted_para_names, FittedPrior.GMMprior.ParameterNames)), 'Asymp']; % fixed RC 20250723
            clear AsympPrior;
        else
            FittedPrior.PriorList = priorList; %fitted_para_names;
        end

        %%% Skip simulating locations if
        % (6) initial likelihood is insane, usually implies something is wrong in data
        ProjStrat = table2struct(locStrategy('Strat0',:)); % use no projection strategy 'Strat0' to run MCMC
        ProjStrat.DeploymentTimes = [];
        ProjStrat.TotalTargetDies = [];
        ProjStrat.DeploymentAreaCoverages = [];
        ProjStrat.DeploymentInfectionCoverages = [];
        if RunInfo.RunMCMC == 1 & ~RunInfo.EnsembleRun % only do this if not doing ensemble activity (projections or psoterior)
            d = length(fitted_para_names(~startsWith(fitted_para_names, 'active_neg_')));
            if Paras.ActiveNeg.Fitting ~= 0
                Data.chain = 0;
                [FittedInitial, Data, AP] = sample_active_neg(d, Data, Paras, fitted_para_names, FittedInitial, FittedPrior, CstrParas, ProjStrat);
            end
            prob = Get_log_Prob(Data, Paras, fitted_para_names, FittedInitial, FittedPrior, CstrParas, ProjStrat);
            if prob == Inf || isnan(prob)
                error('Get_log_Prob(initial condition) = Inf or NaN. Check data and/or initial condition')
            end
        end
%         Data.FileStr = ['_', M, '_']; % for MCMC, Fitted dynamics and ReactInfo
%         FileStr = ['_', M, '_React0_'];

        %%% Run simulation - MCMC part
        if RunMCMC ~= 0

            % save Priors for easy pick up for plotting
            save(RunInfo.FitFilePath('Priors'), 'FittedPrior');
            tic
            HAT_MCMC_Wrapper(RunInfo, Data, Paras, fitted_para_names, FittedInitial, FittedPrior, Initial_sigma, CstrParas, ProjStrat, MachineSetting);
            time=toc;

            % Store location information for use in M9 sequential
            % Bayesian updating - want to have a file with information
            % on each location analysed. This file will get the KL
            % divergence and a status indicator added. The file is
            % sorted on the KL divergence and the status flag is used
            % to identify the current run in the sequence.
            % - shifted to after the MCMC in the hope that this will
            %   avoid any conflicts writign to the file, because of the
            %   probable different run times everywhere.
            if ~isempty(RunInfo.M9seqCSVfile)
                % if exists, load and update
                if exist(RunInfo.M9seqCSVfile, 'file') == 2
                    LocList = readtable(RunInfo.M9seqCSVfile);
                    % is locaion already present? That is, are we on a
                    % re-run of the MCMC?
                    if ~any(strcmp(RunInfo.LocStr,LocList.LocStr)) % not already present
                        nLL = size(LocList,1)+1;
                        LocList.Lv1loc(nLL) = RunInfo.Lvloc(1);
                        LocList.Lv2loc(nLL) = RunInfo.Lvloc(1);
                        LocList.Lv3loc(nLL) = RunInfo.Lvloc(3);
                        LocList.LocStr{nLL} = RunInfo.LocStr;
                        writetable(LocList, RunInfo.M9seqCSVfile);
                    end
                else
                    % else, create CSV file
                    writetable(RunInfo.M9locTable(),RunInfo.M9seqCSVfile);
                end
            end

            fileID = fopen('../Result/MCMCtimes','a');
            fprintf(fileID,'%s %d %d %d %s %s %g\n', Cloc, Lv1loc, Lv2loc, Lv3loc, M, ParaStr, time);
            fclose(fileID);

            % PostProcessor(RunInfo, Data, Paras, FittedPrior, CstrParas, ProjStrat, locFittedPar, MachineSetting)
        end
        %PostProcessor(Data, Paras, FittedPrior, CstrParas, ProjStrat, locFittedPar, Wrapper, MachineSetting)
        if RunPostProcessor ~= 0  % RunEnsProjection ~= 0
            PostProcessor(RunInfo, Data, Paras, FittedPrior, CstrParas, ProjStrat, locFittedPar, MachineSetting)
        end

        %%% Run importance sampling to obtain model evidence
        if RunEvidence ~= 0
            Evidence(RunInfo, RunEvidence, Data, Paras, CstrParas, FittedPrior, ProjStrat, MachineSetting);
        end



        % Merge DATA.GapYear and DATA.GapScreening into DATA.YEAR, Data.Years, Data.PeopleScreened
        ScaledPeopleScreened = [];
        GapPeopleScreened = [];
        DeltaGapYear = 0;

        if length(DATA.GapYear) ~= 0
            %extras = sum(strcmp(DATA.GapScreening(location, :), 'mean') + strcmp(DATA.GapScreening(location, :), 'max') == 0);
            gy = 1;
            while gy <= length(DATA.GapYear) && ~ischar(DATA.GapScreening{location, gy})
                gy = gy + 1;
            end
            extras = gy - 1;
            DeltaGapYear = length(DATA.GapYear) - extras;

            MeanPeopleScreened = round(mean([DATA.SCREENED(location, end - 4 + extras : end) DATA.GapScreening{location, 1 : extras}]));
            MaxPeopleScreened = max([DATA.SCREENED(location, :) DATA.GapScreening{location, 1 : extras}]);
            IntensifiedPeopleScreened = max([round(0.3 * N_H * PopGrowth ^ (DATA.YEAR(end - 2) + extras - PopSizeYear)) MaxPeopleScreened]);
            Data.MeanPeopleScreened = MeanPeopleScreened;
            Data.MaxPeopleScreened = MaxPeopleScreened;
            Data.IntensifiedPeopleScreened = IntensifiedPeopleScreened;

            if extras > 0
                MinPeopleScreened = min([DATA.GapScreening{location, extras}, MeanPeopleScreened]); %GAMBIT
                Data.MinPeopleScreened = MinPeopleScreened; %GAMBIT
            end

            DATA.YEAR = [DATA.YEAR DATA.GapYear];
            Data.Years = DATA.YEAR;
            %VC  add the vector control enlargements for GapYear
            % Check for existence of Gap Year deployment info
            if isfield(DATAVC, 'GapDeploymentTimes')
                Paras.DeploymentTimes = [DATAVC.DeploymentTimes DATAVC.GapDeploymentTimes];
                Paras.TotalTargetDies = [DATAVC.TotalTargetDies DATAVC.GapTotalTargetDies];
                Paras.DeploymentAreaCoverages = [DATAVC.DeploymentAreaCoverages DATAVC.GapDeploymentAreaCoverages];
                Paras.DeploymentInfectionCoverages = [DATAVC.DeploymentInfectionCoverages DATAVC.GapDeploymentInfectionCoverages];
            else
                % default to repeating final fitted year's deployment across Gap Years
                Paras.DeploymentTimes = [DATAVC.DeploymentTimes DATAVC.DeploymentTimes(end)*ones(1,length(DATA.GapYear))+[1:length(DATA.GapYear)]];
                Paras.TotalTargetDies = [DATAVC.TotalTargetDies DATAVC.TotalTargetDies(end)*ones(1,length(DATA.GapYear))];
                Paras.DeploymentAreaCoverages = [DATAVC.DeploymentAreaCoverages DATAVC.DeploymentAreaCoverages(end)*ones(1,length(DATA.GapYear))];
                Paras.DeploymentInfectionCoverages = [DATAVC.DeploymentInfectionCoverages DATAVC.DeploymentInfectionCoverages(end)*ones(1,length(DATA.GapYear))];
            end

            for y = 1 : length(DATA.GapYear)
                switch DATA.GapScreening{location, y}
                    case 'mean'
                        GapPeopleScreened = [GapPeopleScreened MeanPeopleScreened];
                    case 'max'
                        GapPeopleScreened = [GapPeopleScreened MaxPeopleScreened];
                    otherwise % real screening numbers
                        GapPeopleScreened = [GapPeopleScreened DATA.GapScreening{location, y}];
                end
            end

            ScaledPeopleScreened = GapPeopleScreened .* PopGrowth .^ double(PopSizeYear - DATA.GapYear);
        end
        Data.DeltaGapYear = DeltaGapYear;

        % TODO Sam 20260521: Maybe move this into RunInformation?
        strategy_file_varnames = fieldnames(STRAT);
        VCstrat_vars = string(strategy_file_varnames(startsWith(strategy_file_varnames,"VCstrat_")))';
        for varname = VCstrat_vars
            VCstrats.(varname) = STRAT.(varname);
        end

        % Get PostID for counter-factual scenario(CFS); using the same PostID as non-CSF simulations
        clear ProjectionICs
        ProjectionICs.PostID = 0;
        if any(~strcmp(RunCFS, '0'))
            load(erase(RunInfo.ProjFilePath('ProjectionICs'), RunInfo.CFS),'ProjectionICs');

            % No VC CFS
            if any(strcmp(RunCFS, '1'))
                Paras.DeploymentTimes = [];
                Paras.TotalTargetDies = [];
                Paras.DeploymentAreaCoverages = [];
                Paras.DeploymentInfectionCoverages = [];
            end

            % No Ebola CFS
            if any(strcmp(RunCFS, '3'))
                if Paras.PPSstart + Paras.PPSend + Paras.NoPSstart + Paras.NoPSend > 0
                    Paras.PPSstart = 0;
                    Paras.PPSend = 0;
                    Paras.NoPSstart = 0;
                    Paras.NoPSend = 0;

                    if (~strcmp(Cloc,'GIN'))
                        warning('CFS 3 contains hard-coded values for Guinea and the West African Ebola outbrea, but this is not Guinea. Make sure you know what you are doing')
                    end

                    % AS Not working if estimated AS is used prior to Ebola (Need to update 'ActivePos', ActivePosTests, 'ActiveNeg', ActiveNegTests and ActiveNeg)
                    Data.PeopleScreened(15:16) = Data.PeopleScreened(14); % hardcoded
                    Data.ActivePos(15:16) = Data.PeopleScreened(14);
                    IntrpParas.PPSstart = 0;
                    IntrpParas.PPSend = 0;
                    IntrpParas.NoPSstart = 0;
                    IntrpParas.NoPSend = 0;

                    ScreeningInfo = GetScaledScreening(Data.PeopleScreened, ModelYears,...
                                                       Paras.ScreeningBeforeData,...
                                                       Paras.ScreeningCapacity,...
                                                       PopGrowth, N_H, Data.PopSizeYear, IntrpParas);
                    Data.ModelScreeningTime = ScreeningInfo.ModelScreeningTime;
                    Data.ModelScreeningFreq = ScreeningInfo.ModelScreeningFreq;
                    Data.ModelPeopleScreened = ScreeningInfo.ModelPeopleScreened;
                else
                    warning(['No Ebola interruption in ', RunInfo.LocStr])
                end
            end
        end % ScalingUpVC


        NumPosterior = RunProjection; % number of realizations used in Projection
        samples = RunSamples; %10000 / NumPosterior; % 10,000 samples in total by drawing the same number of samples for each realization, fixed value for all strategies
        NumRealisations = max([RunInfo.RunStochasticRealisations 1]);
        %%% Run simulation - Projection part
        if RunProjection ~= 0
            err = 0;
            MultiASrows = [];
            for row = StratMin + 1 : size(locStrategy, 1)
                SizeASnum = length(split(locStrategy.NewASnum{row}, '_'));
                SizeASstrat = length(split(locStrategy.NewASstrat{row}, '_'));
                SizeASyear = length(locStrategy.NewASyear{row});
                if SizeASnum ~= SizeASyear || SizeASstrat ~= SizeASyear
                    warning(['Check the settings of NewASnum, NewASstrat, and NewASyear in ', locStrategy.Properties.RowNames{row}])
                    err = err + 1;
                end

                % MultiASrows = [];
                if SizeASnum > 1
                    MultiASrows = [MultiASrows row];
                end % AddAsStratBack
            end
            if err
                return
            end

            if ~isempty(MultiASrows) && sum(strcmp(locReactivePar.ReactiveASnum, 'AsStrat') + strcmp(locReactivePar.ReactiveASstrat, 'AsStrat')) ~= 0
                warning(['Deterministic simulations only: AsStrat in ReactiveASnum or ReactiveASstrat does not work for ', strjoin(locStrategy.Properties.RowNames(MultiASrows)), '.'])
            end % AddAsStratBack

            if strcmp(MachineSetting.Type, 'cluster')
                pc = parcluster;  %('local');
                pc.NumWorkers = MachineSetting.NumWorkers;
                mkdir(MachineSetting.JobStorageLocation);
                pc.JobStorageLocation = MachineSetting.JobStorageLocation;
            end

            input = load(RunInfo.FitFilePath('Posterior'));
            Posterior = input.Posterior;

            % If using an ensemble model, is the posterior from a
            % recent version of the code
            if RunInfo.EnsembleRun
                if ~isfield(input.EnsembleInfo, 'timestamp') || ~iscell(input.SourceModel)
                    error(['Ensemble posterior appears to be from old code: ' RunInfo.FitFileName('Posterior')])
                end
            end

            Pstr = sort(datasample(1:size(Posterior,1), NumPosterior, 'Replace', false)); % randomly select realizations from Posteior
            %Pstr = [1973 1830 102 847 724 523 400 184 440 1029];
            % Pstr = 1:2000; % Agg in Guinea
            %ImportID = readtable('SampPostID.csv');
            %Pstr = ImportID{:,1}';
            PostID = (all(strcmp(RunCFS, '0'))) * Pstr' + (any(~strcmp(RunCFS, '0'))) * unique(ProjectionICs.PostID,'stable');
            SampPostID = reshape(repmat(PostID', samples, 1), [], 1);

            if Paras.PPSend > Data.Years(end) + 1 && Paras.NoPSend > Data.Years(end) + 1
                error('Current code can not handle both types of PS interuptions in the projection period')
            elseif (Paras.PPSend > Data.Years(end) + 1 && Paras.NoPSend == 0) || (Paras.NoPSend > Data.Years(end) + 1 && Paras.PPSend == 0)
                if sum(~contains([locStrategy.NewPS{:}], 'full')) % has NewPS ~= 'full'
                    error('PPS and NoPS extends into projections, only work with NewPS = full')
                end
                locStrategy.PSintrp{1} = [];
                if Paras.NoPSend == 0 % PPS
                    locStrategy.NewPS(2:end) = repmat({'partial'}, size(locStrategy, 1) - 1, 1);
                    locStrategy.PSintrp(2:end) = repmat({[Data.Years(end) + 1, Paras.PPSend]}, size(locStrategy, 1) - 1, 1);
                else % NoPS
                    locStrategy.NewPS(2:end) = repmat({'no'}, size(locStrategy, 1) - 1, 1);
                    locStrategy.PSintrp(2:end) = repmat({[Data.Years(end) + 1, Paras.NoPSend]}, size(locStrategy, 1) - 1, 1);
                end
            end

            ProjStrategy = locStrategy;
            NumProjStrat = NumStrat;

            % Modify strategy numbers if running projections in fitted period only
            if locStrategy{'Strat1', 'SIMyear'} <= Data.Years(end)
                ProjStrategy = locStrategy('Strat0', :);
                NumProjStrat = 0; % will disable future outputing (i.e. the projection period)
                NumStrat = 1; % will change the size of output vaiables
            end

            NumYear = length(DATA.YEAR(1) : locStrategy{'Strat1', 'SIMyear'}); % fixed value for all strategies
            NumYear0 = length(DATA.YEAR);
            ElimByYears = DATA.YEAR(1) : locStrategy{'Strat1', 'SIMyear'};
            Years0 = Data.Years(1) - Paras.ScreeningBeforeData - 1 : Data.Years(end) - length(DATA.GapYear);

            [ActiveSAll, Active1All, Active2All, ActiveSFPAll, Active1FPAll, Active2FPAll, Passive1All, Passive2All, DeathsAll, PersonYrsSAll, PersonYrs1All, PersonYrs2All, AnimalYrsAll, MeanPrevPctHAll, NewInfHAll, NewInfAAll, RDTSAll, RDT1All, RDT2All, RDTFPAll, TransmissionAll, InfectionAll, PerfectSpecAll] = deal(zeros(NumPosterior * samples * NumRealisations, NumYear, NumStrat)); % M9
            [EventsASAll, EventsVCdeploymentAll, EventsVCtargetdieAll, EventsVCinfectioncoverageAll, EventsVCareacoverageAll, EventsVClengthAll] = deal(zeros(NumPosterior * samples * NumRealisations, NumYear, NumStrat)); % M9
            [SampledActiveSAll, SampledActive1All, SampledActive2All, SampledActiveSFPAll, SampledActive1FPAll, SampledActive2FPAll, SampledPassive1All, SampledPassive2All, SampledDeathsAll, SampledRDTSAll, SampledRDT1All, SampledRDT2All, SampledRDTFPAll] = deal(zeros(NumPosterior * samples * NumRealisations, NumYear, NumStrat)); % M9
            [YEPHP, tLTE, YFiveYearsNoCases, tNRI, SampledYEPHP, SampledYFiveYearsNoCases] = deal(zeros(NumPosterior * samples * NumRealisations, NumStrat + StratMin - 1));
            ReactInfo = [];
            if StratMin ~= 1
                load(RunInfo.ProjFilePathR('Elimination', 0));
                Pstr = PostID';
                Yzeros = zeros(NumPosterior * samples * NumRealisations, NumStrat);
                YEPHP = [YEPHP(:, 1:StratMin-1) Yzeros];
                tLTE = [tLTE(:, 1:StratMin-1) Yzeros];
                YFiveYearsNoCases = [YFiveYearsNoCases(:, 1:StratMin-1) Yzeros];
                tNRI = [tNRI(:, 1:StratMin-1) Yzeros];
                SampledYEPHP = [SampledYEPHP(:, 1:StratMin-1) Yzeros];
                SampledYFiveYearsNoCases = [SampledYFiveYearsNoCases(:, 1:StratMin-1) Yzeros];
                ElimByYears = ElimByYears';

                load(RunInfo.ProjFilePath('ReactInfo'));
                ReactInfo = ReactInfo{ReactInfo.Strategy < StratMin, :};

                Paras.PostRows = 0;
            end
            [PEPHP, PLTE, PFiveYearsNoCases, PNRI, SampledPEPHP, SampledPFiveYearsNoCases] = deal(zeros(length(ElimByYears), NumStrat + StratMin - 1));
            ProjectionICs = zeros(NumPosterior*NumRealisations, 47); % PostID + 46 state variables ('S_H'*4, 'S_A', 'E_H'*4, 'E_A', 'IS_H'*4, 'IS_A', 'I1_H'*4, 'I1_A', 'I2_H'*4, 'I2_A', 'R_H'*4, 'R_A', 'P_V'*2, 'S_V'*2, 'G_V'*2, 'E1_V'*2, 'E2_V'*2, 'E3_V'*2, 'I_V'*2, area_coverage*2) % M9
            [ProjAS, ProjPS1, ProjPS2, ProjTargetDie, ProjTargetFreq] = deal(zeros(NumPosterior, NumYear-NumYear0, NumStrat));
            ResrgYearAll = zeros(NumPosterior, length(Years0), NumStrat);

            if any(strcmp(RunCFS, '2'))
                if all(ismember({'eta_H_amp', 'gamma_H_amp'},fitted_para_names))
                    Posterior.eta_H_amp(:) = 0;
                    Posterior.gamma_H_amp(:) = 0;
                    if all(ismember({'b_eta_H', 'b_gamma_H'},fitted_para_names))
                        Posterior.b_eta_H(:) = 1;
                        Posterior.b_gamma_H(:) = 1;
                    end
                else
                    Paras.eta_H_amp = 0;
                    Paras.gamma_H_amp = 0;
                    Paras.b_eta_H = 0;
                    Paras.b_gamma_H = 0;
                    warning('eta_H_amp and gamma_H_amp are NOT fitted parameters')
                end
            end

            % add eta_H_pre_rapid and gamma_H_pre_rapid to Posterior
            if Paras.d_rapid ~= Inf && ismember('eta_H_amp', Paras.FittedNames)
                if ismember('d_change', Paras.FittedNames) % fitted d_change
                    Posterior.eta_H_pre_rapid = (1 + Posterior.eta_H_amp ./ (1 + exp(-Posterior.d_steep .* (Paras.d_rapid - Posterior.d_change)))) .* Posterior.eta_H;
                    Posterior.gamma_H_pre_rapid = (1 + Posterior.gamma_H_amp ./ (1 + exp(-Posterior.d_steep .* (Paras.d_rapid - Posterior.d_change)))) .* Posterior.gamma_H;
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
            if Paras.PPSstart ~= 0 && strcmp(Paras.PPSlevel, 'fitted') && ismember('eta_H_amp', Paras.FittedNames)
                if ~ismember('b_eta_H_PPS', Paras.FittedNames)
                    error("Missing b_eta_H_PPS, but PPSlevel is fitted")
                end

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

            if strcmp(MachineSetting.Type, 'cluster')
                parpool(pc);
            end

            Paras.eta_H_pre_rapid = 0;
            Paras.gamma_H_pre_rapid = 0;
            Paras.eta_H_pre_PPS = 0;
            Paras.gamma_H_pre_PPS = 0;
            for p = 1 : NumPosterior
                ['Parameter', num2str(PostID(p))];
                Paraz(p) = Paras;
                Dataz(p) = Data;

                if StratMin ~= 1
                    Paraz(p).PostRows = samples * (p - 1) + 1 : samples * p;
                end

                % Replace values of fitted parameters in Paras by the values from Posterior
                for i = 1 : length(fitted_para_names)
                    Paraz(p).(fitted_para_names{i}) = Posterior.(fitted_para_names{i})(PostID(p));
                    % Paraz(p).(fitted_para_names{i}) = Posterior{PostID(p), i};
                end

                % add eta_H_pre_rapid and gamma_H_pre_rapid to Paras
                Paraz(p).eta_H_pre_rapid = Posterior.eta_H_pre_rapid(PostID(p));
                Paraz(p).gamma_H_pre_rapid = Posterior.gamma_H_pre_rapid(PostID(p));

                % add eta_H_pre_PPS and gamma_H_pre_PPS to Paras
                Paraz(p).eta_H_pre_PPS = Posterior.eta_H_pre_PPS(PostID(p));
                Paraz(p).gamma_H_pre_PPS = Posterior.gamma_H_pre_PPS(PostID(p));

                % Update the constrained parameter
                if size(CstrParas, 1) == 1
                    k = [Paraz(p).k1 Paraz(p).k2 Paraz(p).k3 Paraz(p).k4];
                    Paraz(p).(CstrParas.Notation{:}) = 1 - sum(k(~strcmp(CstrParas.Notation, {'k1','k2','k3','k4'})));
                end

                % Update screeening here....
                if Paraz(p).ActiveNeg.Fitting ~= 0
                    for i = 1 : Paraz(p).ActiveNeg.Fitting
                        Dataz(p).ActiveNeg(Paraz(p).ActiveNeg.YearIdx(i)) = Paraz(p).(Paraz(p).ActiveNeg.Notation{i});
                    end
                    scr = GetScaledScreening(Dataz(p).ActivePos+Dataz(p).ActiveNeg, Dataz(p).ModelYears, Paraz(p).ScreeningBeforeData,...
                                             Paraz(p).ScreeningCapacity, PopGrowth, N_H, Dataz(p).PopSizeYear, Paraz(p));
                    Dataz(p).ModelScreeningTime  = scr.ModelScreeningTime;
                    Dataz(p).ModelScreeningFreq  = scr.ModelScreeningFreq;
                    Dataz(p).ModelPeopleScreened = scr.ModelPeopleScreened;
                    Dataz(p).PeopleScreened(Paraz(p).ActiveNeg.YearIdx) = Dataz(p).ActivePos(Paraz(p).ActiveNeg.YearIdx) +...
                                                                          Dataz(p).ActiveNeg(Paraz(p).ActiveNeg.YearIdx);
                end

                % Calculate Data.ModelScreeningTime,
                % Data.ModelScreeningFreq, Data.ModelPeopleScreened based on k1 in Gap years
                ExpectedScreeningTimes = ceil(ScaledPeopleScreened / N_H / Paraz(p).k1);
                ExpectedScreeningTimes(ExpectedScreeningTimes == 0) = 1;
                for y = 1 : length(Dataz(p).GapYear)
                    freq = 365 / ExpectedScreeningTimes(y);
                    time = 1 / ExpectedScreeningTimes(y);
                    number = ScaledPeopleScreened(y) / ExpectedScreeningTimes(y);

                    Dataz(p).ModelScreeningFreq = [Dataz(p).ModelScreeningFreq freq * ones(1, ExpectedScreeningTimes(y))];
                    Dataz(p).ModelScreeningTime = [Dataz(p).ModelScreeningTime Dataz(p).GapYear(y) + (0 : ExpectedScreeningTimes(y) - 1) * time];
                    Dataz(p).ModelPeopleScreened = [Dataz(p).ModelPeopleScreened number * ones(1, ExpectedScreeningTimes(y))];
                end
                Dataz(p).PeopleScreened = [Dataz(p).PeopleScreened GapPeopleScreened];
            end

            if strcmp(MachineSetting.Type, 'cluster')
                parpool(pc);
            end
            if strcmp(MachineSetting.Type, 'series')
                for p = 1 : NumPosterior
                    RunInfo_copy = RunInfo;
                    RunInfo_copy.StochasticModelOptions.base_salt = int32(RunInfo.StochasticModelOptions.base_salt + PostID(p));
                    ProjectionOutputs(p) = Projection(RunInfo_copy, Dataz(p), Paraz(p), ProjStrategy, VCstrats, STRAT.VCvalues, samples, locReactivePar); % single realization and all strategies
                end
            else
                parfor p = 1 : NumPosterior
                    RunInfo_copy = RunInfo;
                    RunInfo_copy.StochasticModelOptions.base_salt = int32(RunInfo.StochasticModelOptions.base_salt + PostID(p));
                    ProjectionOutputs(p) = Projection(RunInfo_copy, Dataz(p), Paraz(p), ProjStrategy, VCstrats, STRAT.VCvalues, samples, locReactivePar); % single realization and all strategies
                end
            end
            if strcmp(MachineSetting.Type, 'cluster')
                delete(gcp('nocreate'));
            end
            clear Paraz Dataz pc;

            rsamples = max([samples 1]);

            FittedElimData = struct();
            [FittedElimData.tLTEFittedPeriod, FittedElimData.tNRIFittedPeriod, FittedElimData.LastCaseFittedPeriod, FittedElimData.LastSampledCaseFittedPeriod] = deal(nan(NumRealisations * NumPosterior, max(NumStrat, 1)));

            for p = 1 : NumPosterior
                Outputs = ProjectionOutputs(p);
                range = (p-1) * rsamples * NumRealisations + 1 : p * rsamples * NumRealisations;

                ActiveSAll(range,:,:) = repelem(Outputs.ActiveS, rsamples, 1);
                Active1All(range,:,:) = repelem(Outputs.Active1, rsamples, 1);
                Active2All(range,:,:) = repelem(Outputs.Active2, rsamples, 1);
                ActiveSFPAll(range,:,:) = repelem(Outputs.ActiveSFP, rsamples, 1);
                Active1FPAll(range,:,:) = repelem(Outputs.Active1FP, rsamples, 1);
                Active2FPAll(range,:,:) = repelem(Outputs.Active2FP, rsamples, 1);
                Passive1All(range,:,:) = repelem(Outputs.Passive1, rsamples, 1);
                Passive2All(range,:,:) = repelem(Outputs.Passive2, rsamples, 1);
                DeathsAll(range,:,:) = repelem(Outputs.Deaths, rsamples, 1);
                PersonYrsSAll(range,:,:) = repelem(Outputs.PersonYrsS, rsamples, 1);
                PersonYrs1All(range,:,:) = repelem(Outputs.PersonYrs1, rsamples, 1);
                PersonYrs2All(range,:,:) = repelem(Outputs.PersonYrs2, rsamples, 1);
                AnimalYrsAll(range,:,:) = repelem(Outputs.AnimalYrs, rsamples, 1);
                MeanPrevPctHAll(range,:,:) = repelem(Outputs.MeanPrevPctH, rsamples, 1);
                NewInfHAll(range,:,:) = repelem(Outputs.NewInfH, rsamples, 1);
                NewInfAAll(range,:,:) = repelem(Outputs.NewInfA, rsamples, 1);
                RDTSAll(range,:,:) = repelem(Outputs.RDTS, rsamples, 1);
                RDT1All(range,:,:) = repelem(Outputs.RDT1, rsamples, 1);
                RDT2All(range,:,:) = repelem(Outputs.RDT2, rsamples, 1);
                RDTFPAll(range,:,:) = repelem(Outputs.RDTFP, rsamples, 1);
                TransmissionAll(range,:,:) = repelem(Outputs.Transmission, rsamples, 1);
                PerfectSpecAll(range,:,:) = repelem(Outputs.PerfectSpec, rsamples, 1);
                YEPHP(range, StratMin:end) = Outputs.YEPHP;
                tLTE(range, StratMin:end) = repelem(Outputs.tLTE, rsamples, 1);
                YFiveYearsNoCases(range, StratMin:end) = Outputs.YFiveYearsNoCases;
                tNRI(range, StratMin:end) = repelem(Outputs.tNRI, rsamples, 1);
                InfectionAll(range,:,:) = repelem(Outputs.Infection, rsamples, 1);

                range = (p-1) * samples * NumRealisations + 1 : p * samples * NumRealisations;
                SampledActiveSAll(range,:,:) = Outputs.SampledActiveS;
                SampledActive1All(range,:,:) = Outputs.SampledActive1;
                SampledActive2All(range,:,:) = Outputs.SampledActive2;
                SampledActiveSFPAll(range,:,:) = Outputs.SampledActiveSFP;
                SampledActive1FPAll(range,:,:) = Outputs.SampledActive1FP;
                SampledActive2FPAll(range,:,:) = Outputs.SampledActive2FP;
                SampledPassive1All(range,:,:) = Outputs.SampledPassive1;
                SampledPassive2All(range,:,:) = Outputs.SampledPassive2;
                SampledDeathsAll(range,:,:) = Outputs.SampledDeaths;
                SampledRDTSAll(range,:,:) = Outputs.SampledRDTS;
                SampledRDT1All(range,:,:) = Outputs.SampledRDT1;
                SampledRDT2All(range,:,:) = Outputs.SampledRDT2;
                SampledRDTFPAll(range,:,:) = Outputs.SampledRDTFP;
                SampledYEPHP(range, StratMin:end) = Outputs.SampledYEPHP;
                SampledYFiveYearsNoCases(range, StratMin:end) = Outputs.SampledYFiveYearsNoCases;

                EventsASAll(range,:,:) = repelem(Outputs.AS, rsamples, 1);
                EventsVCdeploymentAll(range,:,:) = repelem(Outputs.VCdeployment, rsamples, 1);
                EventsVCtargetdieAll(range,:,:) = repelem(Outputs.VCtargetdie, rsamples, 1);
                EventsVCinfectioncoverageAll(range,:,:) = repelem(Outputs.VCinfectioncoverage, rsamples, 1);
                EventsVCareacoverageAll(range,:,:) = repelem(Outputs.VCareacoverage, rsamples, 1);
                EventsVClengthAll(range,:,:) = repelem(Outputs.VClength, rsamples, 1);


                realisation_range = (p-1) * NumRealisations + (1:NumRealisations);
                ProjectionICs(realisation_range, :) = [repmat(PostID(p),[NumRealisations,1]) Outputs.ProjectionICs];
                ReactInfo = [ReactInfo; [repmat(PostID(p), size(Outputs.ReactInfo, 1), 1) Outputs.ReactInfo]];

                for (field = string(fieldnames(FittedElimData))')
                    FittedElimData.(field)(realisation_range,:) = Outputs.FittedElimData.(field);
                end
            end

            if max(ProjStrategy.SIMyear) > Data.Years(end)
                % Calculate elimination probabilities
                for Y = ElimByYears
                    PEPHP(Y-ElimByYears(1)+1, :) = mean(YEPHP <= Y);
                    PLTE(Y-ElimByYears(1)+1, :) = mean(floor(tLTE) <= Y);
                    PFiveYearsNoCases(Y-ElimByYears(1)+1, :) = mean(YFiveYearsNoCases <= Y);
                    PNRI(Y-ElimByYears(1)+1, :) = mean(floor(tNRI) <= Y);
                    SampledPEPHP(Y-ElimByYears(1)+1, :) = mean(SampledYEPHP <= Y);
                    SampledPFiveYearsNoCases(Y-ElimByYears(1)+1, :) = mean(SampledYFiveYearsNoCases <= Y);
                end
                ElimByYears = ElimByYears';
                save(RunInfo.ProjFilePathR('Elimination', 0), 'PostID', 'SampPostID', 'ElimByYears', 'YEPHP', 'tLTE', 'YFiveYearsNoCases', 'tNRI', 'SampledYEPHP', 'SampledYFiveYearsNoCases', 'PEPHP', 'PLTE', 'PFiveYearsNoCases', 'PNRI', 'SampledPEPHP', 'SampledPFiveYearsNoCases');

                % Reactive infomation
                Transmission = DATA.Transmission;
                ReactInfo = array2table(ReactInfo, 'VariableNames', {'Posterior', 'Strategy', 'Reactive', 'SampleID', 'Year', 'AS', 'VC', 'RS', 'Y5', 'RVC', 'PerfectSpec', 'Transmission', 'meff', ...
                                                                     'S_H1', 'S_H2', 'S_H3', 'S_H4', 'S_A', 'E_H1', 'E_H2', 'E_H3', 'E_H4', 'E_A', ...
                                                                     'IS_H1', 'IS_H2', 'IS_H3', 'IS_H4', 'IS_A', ... % M9
                                                                     'I1_H1', 'I1_H2', 'I1_H3', 'I1_H4', 'I1_A', 'I2_H1', 'I2_H2', 'I2_H3', 'I2_H4', 'I2_A', ...
                                                                     'R_H1', 'R_H2', 'R_H3', 'R_H4', 'R_A', ...
                                                                     'P_VC', 'P_VU', 'S_VC', 'S_VU', 'G_VC', 'G_VU', 'E1_VC', 'E1_VU', 'E2_VC', 'E2_VU', 'E3_VC', 'E3_VU', 'I_VC', 'I_VU', 'AreaCovered', 'AreaUncovered'});
                save(RunInfo.ProjFilePath('ReactInfo'), 'ReactInfo')
            end

            % Dynamics - fitted part (strategy 1)
            if StratMin == 1
                Years = DATA.YEAR;
                rsamples = max([samples 1]);
                ActiveS = ActiveSAll(1:rsamples:end, 1:NumYear0, 1);
                Active1 = Active1All(1:rsamples:end, 1:NumYear0, 1);
                Active2 = Active2All(1:rsamples:end, 1:NumYear0, 1);
                ActiveSFP = ActiveSFPAll(1:rsamples:end, 1:NumYear0, 1);
                Active1FP = Active1FPAll(1:rsamples:end, 1:NumYear0, 1);
                Active2FP = Active2FPAll(1:rsamples:end, 1:NumYear0, 1);
                Passive1 = Passive1All(1:rsamples:end, 1:NumYear0, 1);
                Passive2 = Passive2All(1:rsamples:end, 1:NumYear0, 1);
                Deaths = DeathsAll(1:rsamples:end, 1 : NumYear0, 1);
                PersonYrsS = PersonYrsSAll(1:rsamples:end, 1:NumYear0, 1);
                PersonYrs1 = PersonYrs1All(1:rsamples:end, 1:NumYear0, 1);
                PersonYrs2 = PersonYrs2All(1:rsamples:end, 1:NumYear0, 1);
                AnimalYrs  = AnimalYrsAll(1:rsamples:end, 1:NumYear0, 1);
                MeanPrevPctH = MeanPrevPctHAll(1:rsamples:end, 1:NumYear0, 1);
                NewInfH = NewInfHAll(1:rsamples:end, 1:NumYear0, 1);
                NewInfA = NewInfAAll(1:rsamples:end, 1:NumYear0, 1);
                Transmission = TransmissionAll(1:rsamples:end, 1:NumYear0, 1);
                Infection = InfectionAll(1:rsamples:end, 1:NumYear0, 1);
                PerfectSpec = PerfectSpecAll(1:rsamples:end, 1:NumYear0, 1);

                SampledActiveS = SampledActiveSAll(:, 1:NumYear0, 1);
                SampledActive1 = SampledActive1All(:, 1:NumYear0, 1);
                SampledActive2 = SampledActive2All(:, 1:NumYear0, 1);
                SampledActiveSFP = SampledActiveSFPAll(:, 1:NumYear0, 1);
                SampledActive1FP = SampledActive1FPAll(:, 1:NumYear0, 1);
                SampledActive2FP = SampledActive2FPAll(:, 1:NumYear0, 1);
                SampledPassive1 = SampledPassive1All(:, 1:NumYear0, 1);
                SampledPassive2 = SampledPassive2All(:, 1:NumYear0, 1);
                SampledDeaths = SampledDeathsAll(:, 1:NumYear0, 1);

                AS = EventsASAll(:, 1:NumYear0, 1);
                VCdeployment = EventsVCdeploymentAll(:, 1:NumYear0, 1);
                VCtargetdie = EventsVCtargetdieAll(:, 1:NumYear0, 1);
                VCinfectioncoverage = EventsVCinfectioncoverageAll(:, 1:NumYear0, 1);
                VCareacoverage = EventsVCareacoverageAll(:, 1:NumYear0, 1);
                VClength = EventsVClengthAll(:, 1:NumYear0, 1);

                % Generate required samples of screening numbers
                if Paras.ActiveNeg.Fitting > 0
                    SampledScreeningYear = Paras.ActiveNeg.Year';
                    yrIdx = Paras.ActiveNeg.YearIdx;
                    dd = length(fitted_para_names(~startsWith(fitted_para_names, 'active_neg_')));
                    SampledScreening = SampledActive1(:,yrIdx) + ...
                        SampledActive2(:,yrIdx) + SampledActive1FP(:,yrIdx) + ...
                        SampledActive2FP(:,yrIdx) + ...
                    table2array(Posterior(repelem(SampPostID,NumRealisations,1),(dd+1):(dd+Paras.ActiveNeg.Fitting)));
                else
                    [SampledScreening, SampledScreeningYear] = deal('No missing screening number sampling');
                end

                save(RunInfo.ProjFilePath('Fitted'), 'PostID', 'SampPostID', 'Years', 'AS', 'VCdeployment', 'VCtargetdie', 'VCinfectioncoverage', 'VCareacoverage', 'VClength', 'Transmission', 'PerfectSpec', ... % use Data.FileStr because there is no reactive intervention in the past
                     'ActiveS', 'Active1', 'Active2', 'ActiveSFP', 'Active1FP', 'Active2FP', 'Passive1', 'Passive2', 'Deaths', 'PersonYrsS', 'PersonYrs1', 'PersonYrs2', 'AnimalYrs', 'MeanPrevPctH', 'NewInfH', 'NewInfA', 'Infection', ...
                     'SampledActiveS', 'SampledActive1', 'SampledActive2', 'SampledActiveSFP', 'SampledActive1FP', 'SampledActive2FP', 'SampledPassive1', 'SampledPassive2', 'SampledDeaths', ...
                     'SampledScreening', 'SampledScreeningYear') % M9

                % Initial condition for projections
                ProjectionICs = array2table(ProjectionICs, 'VariableNames', {'PostID', 'S_H1', 'S_H2', 'S_H3', 'S_H4', 'S_A', 'E_H1', 'E_H2', 'E_H3', 'E_H4', 'E_A',...
                                                                             'IS_H1', 'IS_H2', 'IS_H3', 'IS_H4', 'IS_A', ... % M9
                                                                             'I1_H1', 'I1_H2', 'I1_H3', 'I1_H4', 'I1_A', 'I2_H1', 'I2_H2', 'I2_H3', 'I2_H4', 'I2_A',...
                                                                             'R_H1', 'R_H2', 'R_H3', 'R_H4', 'R_A',...
                                                                             'P_VC', 'P_VU', 'S_VC', 'S_VU', 'G_VC', 'G_VU', 'E1_VC', 'E1_VU', 'E2_VC', 'E2_VU', 'E3_VC', 'E3_VU', 'I_VC', 'I_VU', 'AreaCovered', 'AreaUncovered'});
                save(RunInfo.ProjFilePath('ProjectionICs'), 'ProjectionICs')
            end

            % Dynamics - projection part
            Years = DATA.YEAR(end) + 1 : max(ProjStrategy.SIMyear);
            for s = 1 : NumProjStrat
                S = ['Strat', num2str(s + StratMin - 1)];

                ActiveS = ActiveSAll(:, NumYear0+1:end, s);
                Active1 = Active1All(:, NumYear0+1:end, s);
                Active2 = Active2All(:, NumYear0+1:end, s);
                ActiveSFP = ActiveSFPAll(:, NumYear0+1:end, s);
                Active1FP = Active1FPAll(:, NumYear0+1:end, s);
                Active2FP = Active2FPAll(:, NumYear0+1:end, s);
                Passive1 = Passive1All(:, NumYear0+1:end, s);
                Passive2 = Passive2All(:, NumYear0+1:end, s);
                Deaths = DeathsAll(:, NumYear0+1:end, s);
                PersonYrsS = PersonYrsSAll(:, NumYear0+1:end, s);
                PersonYrs1 = PersonYrs1All(:, NumYear0+1:end, s);
                PersonYrs2 = PersonYrs2All(:, NumYear0+1:end, s);
                AnimalYrs = AnimalYrsAll(:, NumYear0+1:end, s);
                NewInfH = NewInfHAll(:, NumYear0+1:end, s);
                NewInfA = NewInfAAll(:, NumYear0+1:end, s);
                RDTS = RDTSAll(:, NumYear0+1:end, s);
                RDT1 = RDT1All(:, NumYear0+1:end, s);
                RDT2 = RDT2All(:, NumYear0+1:end, s);
                RDTFP = RDTFPAll(:, NumYear0+1:end, s);
                Transmission = TransmissionAll(:, NumYear0+1:end, s);
                Infection = InfectionAll(:, NumYear0+1:end, s);
                PerfectSpec = PerfectSpecAll(:, NumYear0+1:end, s);

                SampledActiveS = SampledActiveSAll(:, NumYear0+1:end, s);
                SampledActive1 = SampledActive1All(:, NumYear0+1:end, s);
                SampledActive2 = SampledActive2All(:, NumYear0+1:end, s);
                SampledActiveSFP = SampledActiveSFPAll(:, NumYear0+1:end, s);
                SampledActive1FP = SampledActive1FPAll(:, NumYear0+1:end, s);
                SampledActive2FP = SampledActive2FPAll(:, NumYear0+1:end, s);
                SampledPassive1 = SampledPassive1All(:, NumYear0+1:end, s);
                SampledPassive2 = SampledPassive2All(:, NumYear0+1:end, s);
                SampledRDTS = SampledRDTSAll(:, NumYear0+1:end, s);
                SampledRDT1 = SampledRDT1All(:, NumYear0+1:end, s);
                SampledRDT2 = SampledRDT2All(:, NumYear0+1:end, s);
                SampledRDTFP = SampledRDTFPAll(:, NumYear0+1:end, s);
                SampledDeaths = SampledDeathsAll(:, NumYear0+1:end, s);

                AS = EventsASAll(:, NumYear0+1:end, s);
                VCdeployment = EventsVCdeploymentAll(:, NumYear0+1:end, s);
                VCtargetdie = EventsVCtargetdieAll(:, NumYear0+1:end, s);
                VCinfectioncoverage = EventsVCinfectioncoverageAll(:, NumYear0+1:end, s);
                VCareacoverage = EventsVCareacoverageAll(:, NumYear0+1:end, s);
                VClength = EventsVClengthAll(:, NumYear0+1:end, s);

                save(RunInfo.ProjFilePathSR('Projection', s + StratMin - 1, 0), 'PostID', 'SampPostID', 'Years', 'AS', 'VCdeployment', 'VCtargetdie', 'VCinfectioncoverage', 'VCareacoverage', 'VClength', 'Transmission', 'PerfectSpec', ...
                     'ActiveS', 'Active1', 'Active2', 'ActiveSFP', 'Active1FP', 'Active2FP', 'Passive1', 'Passive2', 'Deaths', 'PersonYrsS', 'PersonYrs1', 'PersonYrs2', 'AnimalYrs', 'NewInfH', 'NewInfA', 'Infection', ...
                     'SampledActiveS', 'SampledActive1', 'SampledActive2', 'SampledActiveSFP', 'SampledActive1FP', 'SampledActive2FP', 'SampledPassive1', 'SampledPassive2', 'SampledDeaths', ...
                     'RDTS', 'RDT1', 'RDT2', 'RDTFP', 'SampledRDTS', 'SampledRDT1', 'SampledRDT2', 'SampledRDTFP') % M9
            end
        end

        %%% Run simulation - Reacive part
        if RunReactive ~= 0
            if strcmp(MachineSetting.Type, 'cluster')
                pc = parcluster;  %('local');
                pc.NumWorkers = MachineSetting.NumWorkers;
                mkdir(MachineSetting.JobStorageLocation);
                pc.JobStorageLocation = MachineSetting.JobStorageLocation;
            end

            input = load(RunInfo.ProjFilePath('ReactInfo'));
            ReactInfo = input.ReactInfo;
            %InTabs = load(['Paras_', ParaStr, '.mat']);
            for row  = 2 : size(locReactivePar, 1)
                R = locReactivePar.Properties.RowNames{row};
                switch locReactivePar.ReactiveASnum{R}
                    case 'mean'
                        locReactivePar.ReactiveASnum{R} = Data.MeanPeopleScreened;
                    case 'max'
                        locReactivePar.ReactiveASnum{R} = Data.MaxPeopleScreened;
                    case 'intensified'
                        locReactivePar.ReactiveASnum{R} = Data.IntensifiedPeopleScreened;
                    case 'off'
                        locReactivePar.ReactiveASnum{R} = 0;
                    case 'AsStrat' % AddAsStratBack
                        % Update number in Reactive.m
                    otherwise
                        if ischar(locReactivePar.ReactiveASnum{R}) % percentage 'x%'
                            locReactivePar.ReactiveASnum{R} = round(0.01 * str2num(locReactivePar.ReactiveASnum{R}(1 : end - 1)) * N_H * PopGrowth ^ (Data.Years(end - 2 - Data.DeltaGapYear) - Data.PopSizeYear));
                        end
                end

                switch locReactivePar.OneoffASnum{R}
                    case 'mean'
                        locReactivePar.OneoffASnum{R} = Data.MeanPeopleScreened;
                    case 'max'
                        locReactivePar.OneoffASnum{R} = Data.MaxPeopleScreened;
                    case 'intensified'
                        locReactivePar.OneoffASnum{R} = Data.IntensifiedPeopleScreened;
                    case 'off'
                        locReactivePar.OneoffASnum{R} = 0;
                    case 'AsStrat' % AddAsStratBack
                        % Update number in Reactive.m
                    otherwise
                        if ischar(locReactivePar.OneoffASnum{R}) % percentage 'x%'
                            locReactivePar.OneoffASnum{R} = round(0.01 * str2num(locReactivePar.OneoffASnum{R}(1 : end - 1)) * N_H * PopGrowth ^ (Data.Years(end - 2 - Data.DeltaGapYear) - Data.PopSizeYear));
                        end
                end
            end

            if strcmp(MachineSetting.Type, 'cluster')
                parpool(pc);
            end
            if strcmp(MachineSetting.Type, 'series')
                for s = 1 : NumStrat
                    %Rinfo = ReactInfo(ReactInfo.Strategy == s, :);
                    %['Strat', num2str(s)]
                    S = ['S', num2str(s + StratMin - 1)]; % MultiStratInReact
                    locStratReactivePar = locReactivePar(contains(locReactivePar.Strat, {strcat(S, '.'), 'All'}), :); % MultiStratInReact
                    locStratReactivePar.Properties.RowNames = strtok(locStratReactivePar.Properties.RowNames, '['); % MultiStratInReact
                    ReactOutputs(s) = Reactive(RunInfo, Data, Paras, CstrParas, locStrategy, s + StratMin - 1, locStratReactivePar, ReactInfo(ReactInfo.Strategy == s + StratMin - 1, :), RunCFS, FittedElimData);
                end
            else
                parfor s = 1 : NumStrat
                    %Rinfo = ReactInfo(ReactInfo.Strategy == s, :);
                    %['Strat', num2str(s)]
                    S = ['S', num2str(s + StratMin - 1)]; % MultiStratInReact
                    locStratReactivePar = locReactivePar(contains(locReactivePar.Strat, {strcat(S, '.'), 'All'}), :); % MultiStratInReact
                    locStratReactivePar.Properties.RowNames = strtok(locStratReactivePar.Properties.RowNames, '['); % MultiStratInReact
                    ReactOutputs(s) = Reactive(RunInfo, Data, Paras, CstrParas, locStrategy, s + StratMin - 1, locStratReactivePar, ReactInfo(ReactInfo.Strategy == s + StratMin - 1, :), RunCFS, FittedElimData);
                end
            end
            if strcmp(MachineSetting.Type, 'cluster')
                delete(gcp('nocreate'));
            end
            clear pc;

            ElimByYears = ReactOutputs(1).('React1').ElimByYears; % MultiStratInReact
            PostID = ReactOutputs(1).('React1').PostID; % MultiStratInReact
            SampPostID = ReactOutputs(1).('React1').SampPostID; % MultiStratInReact
            for r = 1 : NumReact
                R = ['React', num2str(r)];
                %numrows = NumPosterior * samples * NumRealisations; % NOT working when running reactive only because NumPosterior = 0
                [YEPHP, tLTE, YFiveYearsNoCases, tNRI, SampledYEPHP, SampledYFiveYearsNoCases] = deal(zeros(length(PostID) * samples * NumRealisations, NumStrat + StratMin - 1)); % fix crashing when running reactive only
                [PEPHP, PLTE, PFiveYearsNoCases, PNRI, SampledPEPHP, SampledPFiveYearsNoCases] = deal(zeros(length(ElimByYears), NumStrat + StratMin - 1));

                if StratMin ~= 1
                    input = load(RunInfo.ProjFilePathR('Elimination', r));
                    YEPHP(:, 1:StratMin) = input.YEPHP(:, 1:StratMin);
                    tLTE(:, 1:StratMin) = input.tLTE(:, 1:StratMin);
                    YFiveYearsNoCases(:, 1:StratMin) = input.YFiveYearsNoCases(:, 1:StratMin);
                    tNRI(:, 1:StratMin) = input.tNRI(:, 1:StratMin);
                    SampledYEPHP(:, 1:StratMin) = input.SampledYEPHP(:, 1:StratMin);
                    SampledYFiveYearsNoCases(:, 1:StratMin) = input.SampledYFiveYearsNoCases(:, 1:StratMin);
                    PEPHP(:, 1:StratMin) = input.PEPHP(:, 1:StratMin);
                    PLTE(:, 1:StratMin) = input.PLTE(:, 1:StratMin);
                    PFiveYearsNoCases(:, 1:StratMin) = input.PFiveYearsNoCases(:, 1:StratMin);
                    PNRI(:, 1:StratMin) = input.PNRI(:, 1:StratMin);
                    SampledPEPHP(:, 1:StratMin) = input.SampledPEPHP(:, 1:StratMin);
                    SampledPFiveYearsNoCases(:, 1:StratMin) = input.SampledPFiveYearsNoCases(:, 1:StratMin);
                end

                for s = 1 : NumStrat
                    Outputs = ReactOutputs(s).(R);

                    if (RunInfo.RunStochasticRealisations == 0)
                        NewInfH = Outputs.NewInfH;
                        NewInfA = Outputs.NewInfA;
                        NewInf = NewInfH + NewInfA;
                        NoNewInfidx = table2array(rowfun(@(NewInf)(max([find(NewInf >= Paras.EOTthreshold, 1, 'last') 0])), table(NewInf))) + 1;
                        for row = 1 : length(PostID) * samples * NumRealisations % fix crashing when running reactive only
                            Outputs.NewInfH(row, NoNewInfidx(row) : end) = 0;
                            Outputs.NewInfA(row, NoNewInfidx(row) : end) = 0;
                        end
                    end

                    save(RunInfo.ProjFilePathSR('Projection', s+StratMin-1, r), '-struct', 'Outputs', 'PostID', 'SampPostID', 'Years', 'AS', 'VCdeployment', 'VCtargetdie', 'VCinfectioncoverage', 'VCareacoverage', 'VClength', 'RVCunits', 'Transmission', 'PerfectSpec', 'ReactStats', ...
                         'ActiveS', 'Active1', 'Active2', 'ActiveSFP', 'Active1FP', 'Active2FP', 'Passive1', 'Passive2', 'Deaths', 'PersonYrsS', 'PersonYrs1', 'PersonYrs2', 'AnimalYrs', 'NewInfH', 'NewInfA', 'Infection', ...
                         'SampledActiveS', 'SampledActive1', 'SampledActive2', 'SampledActiveSFP', 'SampledActive1FP', 'SampledActive2FP', 'SampledPassive1', 'SampledPassive2', 'SampledDeaths', ...
                         'RDTS', 'RDT1', 'RDT2', 'RDTFP', 'SampledRDTS', 'SampledRDT1', 'SampledRDT2', 'SampledRDTFP', 'PSScaleback') % M9

                    YEPHP(:, s+StratMin-1) = ReactOutputs(s).(R).YEPHP;
                    tLTE(:, s+StratMin-1) = ReactOutputs(s).(R).tLTE;
                    YFiveYearsNoCases(:, s+StratMin-1) = ReactOutputs(s).(R).YFiveYearsNoCases;
                    tNRI(:, s+StratMin-1) = ReactOutputs(s).(R).tNRI;
                    SampledYEPHP(:, s+StratMin-1) = ReactOutputs(s).(R).SampledYEPHP;
                    SampledYFiveYearsNoCases(:, s+StratMin-1) = ReactOutputs(s).(R).SampledYFiveYearsNoCases;
                    PEPHP(:, s+StratMin-1) = ReactOutputs(s).(R).PEPHP;
                    PLTE(:, s+StratMin-1) = ReactOutputs(s).(R).PLTE;
                    PFiveYearsNoCases(:, s+StratMin-1) = ReactOutputs(s).(R).PFiveYearsNoCases;
                    PNRI(:, s+StratMin-1) = ReactOutputs(s).(R).PNRI;
                    SampledPEPHP(:, s+StratMin-1) = ReactOutputs(s).(R).SampledPEPHP;
                    SampledPFiveYearsNoCases(:, s+StratMin-1) = ReactOutputs(s).(R).SampledPFiveYearsNoCases;
                end
                save(RunInfo.ProjFilePathR('Elimination', r), 'PostID', 'SampPostID', 'ElimByYears', 'YEPHP', 'tLTE', 'YFiveYearsNoCases', 'tNRI', 'SampledYEPHP', 'SampledYFiveYearsNoCases', 'PEPHP', 'PLTE', 'PFiveYearsNoCases', 'PNRI', 'SampledPEPHP', 'SampledPFiveYearsNoCases');
            end
        end
    end
end
