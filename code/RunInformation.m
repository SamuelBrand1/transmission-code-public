classdef RunInformation
    % Primarily designed for use in applying revised file naming
    % conventions:
    %   - Store components of filenames and filepaths
    %   - Provide methods to create filenames and filepaths    
    properties
        LocStr
        Ctry
        Model
        NumModel
        currentModelIdx {mustBeInteger, mustBePositive}
        FitDataStr
        FitDataID
        DataStr
        DataID
        FitMethod
        ParaStr
        ParaID
        ProjMethod
        CFS
        StratDefStr
        StratID
        Lvloc
        DataDir
        DataPath
        VCDataFile
        VCDataPath
        names
        fullnames
        locationIdx
        Dir
        ParasFile
        OutputParasPath
        StratDefFile
        OutputStratDefPath
        RunMCMC
        MCMCSettings
        RunProjection
        EnsembleRun
        CreateEnsemblePosterior
        RunEnsProjection
        EnsModelIdx
        RunSamples
        RunStochasticRealisations
        RunReactive
        RunCFS
        StratMin
        iM9seq
        iM9seqStr
        iAsymptomaticParas
        iM9seqCSVfile
        StochasticModelOptions
    end
    
    methods
        function validate(obj)
            if obj.RunStochasticRealisations > 0 && obj.RunReactive > 0 && obj.RunSamples ~= 1
                error( ...
                    "Cannot run Stochastic Reactive projections with multiple samples per realisation. "+...
                    "This is because it is possible to make reactvie decisions based on sampled case reporting, "+...
                    "so the transmission is dependent on the sampling process. "+...
                    "Please set RunSamples to one and increase the number of stochastic realisations instead." ...
                )
            end
        end

        function obj = RunInformation(Cloc, Lv1loc, Lv2loc, Lv3loc,...
                Model, EndCaseStr, EndScrStr, ParaStr, StratDefStr,...
                RunMCMC, MCMCOptions, RunProjection, CreateEnsemblePosterior, RunEnsProjection, ...
                RunSamples, RunStochasticRealisations, RunReactive, RunCFS, StratMin, StochasticModelOptions)
            %RunInformation Construct an instance of this class.
            %   Stores a lot of run-related information used in
            %   constructing filenames/filepaths
            
            % Fitting method hard-coded for now
            obj.FitMethod = 'MCMC';
            if RunStochasticRealisations > 0
                obj.ProjMethod = 'StochProj';
                if RunEnsProjection == 2
                    RunStochasticRealisations = 0;
                end
            else
                obj.ProjMethod = 'DetProj';
            end
            % hard-coded results directory
            ResDir = '../Result/';
            if exist(ResDir,'dir') == 0
                mkdir(ResDir);
            end

            CFS = {'_NoVC', '_NoPSImp', '_NoEbola', '_NoGFfunding'};
            cfs = '';
            if any(~strcmp(RunCFS, '0'))
                cfs = '(CFS';
                if any(strcmp(RunCFS, '1'))
                    cfs = strcat(cfs, CFS{1});
                end
                if any(strcmp(RunCFS, '2'))
                    cfs = strcat(cfs, CFS{2});
                end
                if any(strcmp(RunCFS, '3'))
                    cfs = strcat(cfs, CFS{3});
                end
                if any(strcmp(RunCFS, '4'))
                    cfs = strcat(cfs, CFS{4});
                end
                cfs = strcat(cfs, ')');
            end
            obj.CFS = cfs;

            obj.Model = Model;
            obj.NumModel = length(Model);
            obj.currentModelIdx = 1;
            % Is this an ensemble run?
            %  - either creating posterior or projections
            obj.EnsembleRun = RunEnsProjection ~= 0 || CreateEnsemblePosterior ~= 0 ;
            if obj.EnsembleRun % ensemble
                EnsModel = 'Ens';
                for i = 1:length(Model)
                    EnsModel = [EnsModel, Model{i}];
                end
                obj.Model{obj.NumModel+1} = EnsModel;
                obj.EnsModelIdx = obj.NumModel+1;
                obj.currentModelIdx = obj.EnsModelIdx;
            end
            obj.Ctry = Cloc;
            EndCaseStr = strtrim(EndCaseStr);
            obj.FitDataStr = EndCaseStr;
            obj.FitDataID  = ['_Data', Cloc, obj.FitDataStr];
            EndScrStr = strtrim(EndScrStr);
            if isempty(EndScrStr) || strcmp(EndScrStr, EndCaseStr)
                DataStr = strtrim(EndCaseStr);
            else
                DataStr = [strtrim(EndCaseStr) '[' EndScrStr ']'];
            end
            obj.DataStr = DataStr;
            obj.DataID  = ['_Data', Cloc, DataStr];
            obj.ParaStr = strtrim(ParaStr);
            obj.ParaID  = ['_Paras', extractBefore(strcat(obj.ParaStr, '-'), '-')];
            obj.StratDefStr = strtrim(StratDefStr);
            obj.StratID = ['_StratDef', extractBefore(strcat(obj.StratDefStr, '-'), '-')];
            obj.Lvloc = [Lv1loc, Lv2loc, Lv3loc];
            switch Cloc
                case {'GIN', 'TCD', 'CMR'}
                    if Lv1loc ~= 0 % focus level simulation
                        DataDir = ['../Data/', Cloc, DataStr];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        f.name = strcat('F', num2str(Lv1loc), '_', CCLOC{Lv1loc});
                        names = {f.name, Cloc};
                        fullnames = {append(Cloc,'_',f.name), Cloc};
                        location = Lv1loc;
                        Dir = [ResDir, Cloc, '/', f.name, '/'];
                    end
                case 'CIV'
                    if Lv2loc ~= 0 % sub-prefecture level simulation
                        d = dir(['../Data/', Cloc, DataStr, '/D', num2str(Lv1loc), '_*']);
                        DataDir = ['../Data/', Cloc, DataStr, '/', d.name];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        s.name = strcat('S', num2str(Lv2loc), '_', CCLOC{Lv2loc});
                        names = {s.name, d.name, Cloc};
                        fullnames = {append(Cloc,'_D',num2str(Lv1loc),'_',s.name), append(Cloc, '_', d.name), Cloc};
                        location = Lv2loc;
                        Dir = [ResDir, Cloc, '/', d.name, '/', s.name, '/'];

                    elseif Lv1loc ~= 0 % health district level simulation
                        DataDir = ['../Data/', Cloc, DataStr];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        d.name = strcat('D', num2str(Lv1loc), '_', CCLOC{Lv1loc});
                        names = {d.name, Cloc};
                        fullnames = {append(Cloc,'_',d.name), Cloc};
                        location = Lv1loc;
                        Dir = [ResDir, Cloc, '/', d.name, '/'];

                    end
                case 'DRC'
                    if Lv3loc ~= 0 % health Area level simulation
                        c = dir(['../Data/', Cloc, DataStr, '/C', num2str(Lv1loc), '_*']);
                        z = dir(['../Data/', Cloc, DataStr, '/', c.name, '/Z', num2str(Lv2loc), '_*']);
                        DataDir = ['../Data/', Cloc, DataStr, '/', c.name, '/', z.name];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        a.name = strcat('A', num2str(Lv3loc), '_', CCLOC{Lv3loc});
                        names = {a.name, z.name, c.name, Cloc};
                        fullnames = {append(Cloc,'_C',num2str(Lv1loc),'_Z',num2str(Lv2loc),'_',a.name), append(Cloc,'_C',num2str(Lv1loc),'_',z.name), append(Cloc, '_', c.name), Cloc};
                        location = Lv3loc;
                        Dir = [ResDir, Cloc, '/', c.name, '/', z.name, '/', a.name, '/'];
                    elseif Lv2loc ~= 0 % health Zone level simulation
                        c = dir(['../Data/', Cloc, DataStr, '/C', num2str(Lv1loc), '_*']);
                        DataDir = ['../Data/', Cloc, DataStr, '/', c.name];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        z.name = strcat('Z', num2str(Lv2loc), '_', CCLOC{Lv2loc});
                        names = {z.name, c.name, Cloc};
                        fullnames = {append(Cloc,'_C',num2str(Lv1loc),'_',z.name), append(Cloc, '_', c.name), Cloc};
                        location = Lv2loc;
                        Dir = [ResDir, Cloc, '/', c.name, '/', z.name, '/'];
                    elseif Lv1loc ~= 0 % coordination level simulation
                        DataDir = ['../Data/', Cloc, DataStr];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        c.name = strcat('P', num2str(Lv1loc), '_', CCLOC{Lv1loc});
                        names = {c.name, Cloc};
                        fullnames = {append(Cloc, '_', c.name), Cloc};
                        location = Lv1loc;
                        Dir = [ResDir, Cloc, '/', c.name, '/'];
                    end
                case 'UGA'
                    if Lv2loc ~= 0 % county level simulation
                        d = dir(['../Data/', Cloc, DataStr, '/D', num2str(Lv1loc), '_*']);
                        DataDir = ['../Data/', Cloc, DataStr, '/', d.name];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        c.name = strcat('C', num2str(Lv2loc), '_', CCLOC{Lv2loc});
                        names = {c.name, d.name, Cloc};
                        fullnames = {append(Cloc,'_D',num2str(Lv1loc),'_',c.name), append(Cloc, '_', d.name), Cloc};
                        location = Lv2loc;
                        Dir = [ResDir, Cloc, '/', d.name, '/', c.name, '/'];
                    elseif Lv1loc ~= 0 % district level simulation
                        DataDir = ['../Data/', Cloc, DataStr];
                        DataPath = [DataDir, '/Data.mat'];
                        load(DataPath, 'CCLOC', 'LOCSTR');
                        d.name = strcat('D', num2str(Lv1loc), '_', CCLOC{Lv1loc});
                        names = {d.name, Cloc};
                        fullnames = {append(Cloc, '_', d.name), Cloc};
                        location = Lv1loc;
                        Dir = [ResDir, Cloc, '/', d.name, '/'];
                    end
                otherwise
                    error(['ERROR unknown country code: ', Cloc])
            end
            obj.LocStr = LOCSTR{location};
            obj.DataDir = DataDir;
            obj.DataPath = DataPath;
            obj.VCDataFile = ['DataVC_', obj.LocStr, '.mat'];
            obj.VCDataPath = [obj.DataDir, '/', obj.VCDataFile];
            obj.names = names;
            obj.fullnames = fullnames;
            obj.locationIdx = location;
            obj.Dir = Dir;
            obj.ParasFile = ['Paras_', obj.Ctry, obj.DataStr, '_', obj.ParaStr, '.mat'];
            obj.OutputParasPath = [ResDir, obj.ParasFile];
            if not(isempty(obj.StratDefStr))
                obj.StratDefFile =['StratDef_', obj.Ctry, obj.DataStr, '_', obj.StratDefStr, '.mat'];
                obj.OutputStratDefPath = [ResDir, obj.StratDefFile];
            end
            if obj.EnsembleRun && RunMCMC ~= 0
                obj.RunMCMC = 0;
                warning('This is an ensemble run: requested MCMC run has been blocked')
            else
                obj.RunMCMC = RunMCMC;
            end
            obj.iM9seq = false(1,length(obj.Model));
            obj.iM9seqStr = cell(1,length(obj.Model));
            obj.iAsymptomaticParas = cell(1,length(obj.Model));
            obj.iM9seqCSVfile = cell(1,length(obj.Model));
            % *****   MCMC options   *****
            %  - set default values for:
            %    n_chains - number of MCMC chains
            %    sample_size - number of samples from each chain, total sample size=n_chains*sample_size
            %    initial_period - number of iterations with non-adaptive updates at the beginning, before we start learning the covariance matrix
            %    learning_period - number of iterations with non-adaptive updates after the initial_period, during which we start learning the covariance matrix
            %    max_burnin - the maximum length of burnin
            %    thresholds for convergence diagnostic, the aim is to drop below these thresholds
            %      burnin_threshold - threshold for the convergence diagnostic when applied within chain during the burnin
            %      cross_burnin_threshold: threshold for the convergence diagnostic when applied between chain during the burnin
            %      convergence_threshold: threshold for the convergence diagnostic when applied to the post-burnin, post-thinned posterior sample
            %      min_ess: minimum effective sample size, set to half of the total sample size. MCMC can be ended when min_ess has been reached
            %    max_thin: the maximum factor for thinning
            %    Adaptive MCMC controls
            %      n0 - controls the rate at which the covariance matrix drifts towards the empirical covariance matrix
            %      m0 - controls the rate at which MCMCAdapt.lambda tends to one.
            %    M9 sequential updating fitting
            %      M9seq - boolean, are we doing sequential fitting
            %      M9seqStr - identifier string specific to this set of M9 analyses
            n_chains = 2;       %number of chains
            sample_size = 1000; %number of samples from each chain
            obj.MCMCSettings=struct(...
                'run_type',  RunMCMC,...
                'n_chains',  n_chains,...
                'sample_size',  sample_size,...
                'initial_period',  1000,...
                'learning_period',  0,...
                'burnin_threshold',  1.2,...
                'cross_burnin_threshold',  1.5, ...
                'convergence_threshold',  1.2,...
                'max_burnin',  100000,...
                'min_ess',  round(0.5*n_chains*sample_size),...
                'max_thin',  200,...
                'n0',  10, ...
                'm0',  50);
            % - overwrite with supplied values
            option_names = fieldnames(MCMCOptions);
            d = length(option_names);
            if d ~= 0
                for i = 1:d
                    % if Bayesian Seq Updating for M9 has been specified
                    if strcmp('M9seqStr', option_names{i})
                        model9 = find(strcmp('M9', obj.Model), 1); % test for M9 being fitted
                        if ~isempty(model9)
%                            obj.M9seq(model9) = ~isempty(strtrim(MCMCOptions.(option_names{i})));
                            obj.iM9seqStr{model9} = strtrim(MCMCOptions.(option_names{i}));
                            obj.iAsymptomaticParas{model9} = ...
                                {'p_BS', 'x', 'theta', 'omega_IS', 'omega_IB'};
                            if ~isempty(MCMCOptions.M9seqStr)
                                obj.iM9seqCSVfile{model9} = ...
                                    [ResDir, 'M9seq_ID', MCMCOptions.(option_names{i}), ...
                                     '_Data', obj.Ctry, obj.FitDataStr, ...
                                     obj.ParaID, '.csv'];
                            else
                                obj.iM9seqCSVfile{model9} = '';
                            end
                        end
                    elseif strcmp('M9seq', option_names{i})
                        model9 = find(strcmp('M9', obj.Model), 1); % test for M9 being fitted
                        if ~isempty(model9)
                            obj.iM9seq(model9) = MCMCOptions.(option_names{i});
                            obj.iAsymptomaticParas{model9} = ...
                                {'p_BS', 'x', 'theta', 'omega_IS', 'omega_IB'};
                        end
                    else
                        obj.MCMCSettings.(option_names{i}) = MCMCOptions.(option_names{i});
                    end
                end
                % if min_ess hasn't been manually set, auto-generate
                if ~isfield(MCMCOptions,'min_ess')
                    obj.MCMCSettings.min_ess = round(0.5*obj.MCMCSettings.n_chains*obj.MCMCSettings.sample_size);
                end
            end
            % *****   end of MCMC options   *****
            obj.RunProjection = RunProjection;
            obj.CreateEnsemblePosterior = CreateEnsemblePosterior;
            obj.RunEnsProjection = RunEnsProjection;
            obj.RunSamples = RunSamples;
            obj.RunStochasticRealisations = RunStochasticRealisations;
            obj.RunReactive = RunReactive;
            obj.RunCFS = RunCFS;
            obj.StratMin = StratMin;
            obj.StochasticModelOptions = StochasticModelOptions;

            obj.validate()
        end
        
        function fn = FitFileName(obj, descriptor, varargin)
            %FitFileName file *name* generator for fitting of model
            %   Descriptor : eg 'Posterior', 'Fitted'
            %   optional file suffix: defaults to ".mat"
            if nargin == 2
                sfx = '.mat';
            else
                sfx = varargin{1};
            end
            MethMod = ['_', obj.FitMethod, '_', obj.Model{obj.currentModelIdx}, '_'];
            fn = [descriptor, MethMod, obj.LocStr, obj.FitDataID, obj.ParaID, sfx];
        end
        
        function fn = ProjFileName(obj, descriptor)
            %FileNameR file *name* generator including Reactive stategy
            %   Descriptor : eg 'Fitted'
            %   ReactJ : integer reactive strategy identifier
            MethMod = ['_', obj.FitMethod, '_', obj.ProjMethod, obj.CFS, '_',...
                obj.Model{obj.currentModelIdx}, '_'];
            fn = [descriptor, MethMod, obj.LocStr, obj.DataID,...
                  obj.ParaID, obj.StratID, '.mat'];
        end
        
        function fn = ProjFileNameR(obj, descriptor, ReactJ)
            %FileNameR file *name* generator including Reactive stategy
            %    - across Strategies, within Reactive strategy eg Elimination*.mat
            %   Descriptor : eg 'Elimination'
            %   ReactJ : integer reactive strategy identifier
            MethMod = ['_', obj.FitMethod, '_', obj.ProjMethod, obj.CFS, '_', obj.Model{obj.currentModelIdx},...
                '_React', num2str(ReactJ), '_'];
            fn = [descriptor, MethMod, obj.LocStr, obj.DataID,...
                  obj.ParaID, obj.StratID, '.mat'];
        end
        
        function fn = ProjFileNameSR(obj, descriptor, StratI, ReactJ)
            %ProjFileName file *name* generator including Strategy and Reactive strategy
            %    - within Strategy and within Reactive strategy eg Projection outputs
            %   Descriptor : eg 'Projection'
            %   StratI : integer strategy identifier
            %   ReactJ : integer reactive strategy identifier
            MethMod = ['_', obj.FitMethod, '_', obj.ProjMethod, obj.CFS, '_', obj.Model{obj.currentModelIdx},...
                '_Strat', num2str(StratI), '_React', num2str(ReactJ), '_'];
            fn = [descriptor, MethMod, obj.LocStr, obj.DataID,...
                  obj.ParaID, obj.StratID, '.mat'];
        end

        function fp = FitFilePath(obj, descriptor, varargin)
            %FitFilePath file *path* generator for fitting of model
            %   (path equivalent to FitFileName)
            %   Descriptor : eg 'Posterior', 'Fitted'
            %   optional file suffix: defaults to ".mat"
            if nargin == 2
                sfx = '.mat';
            else
                sfx = varargin{1};
            end
            fn = obj.FitFileName(descriptor, sfx);
            fp = [obj.Dir fn];
        end

        function fp = ProjFilePath(obj, descriptor)
            %ProjFilePathR file *path* generator for fitting of model
            %   (path equivalent to ProjFileNameR)
            %   Descriptor : eg 'Fitted'
            fn = obj.ProjFileName(descriptor);
            fp = [obj.Dir fn];
        end

        function fp = ProjFilePathR(obj, descriptor, ReactJ)
            %ProjFilePathR file *path* generator for fitting of model
            %   (path equivalent to ProjFileNameR)
            %   Descriptor : eg 'Posterior', 'Fitted'
            %   ReactJ : integer reactive strategy identifier
            fn = obj.ProjFileNameR(descriptor, ReactJ);
            fp = [obj.Dir fn];
        end

        function fp = ProjFilePathSR(obj, descriptor, StratI, ReactJ)
            %ProjFilePathSR file *path* generator for fitting of model
            %   (path equivalent to ProjFileNameSR)
            %   Descriptor : eg 'Posterior', 'Fitted'
            %   StratI : integer strategy identifier
            %   ReactJ : integer reactive strategy identifier
            fn = obj.ProjFileNameSR(descriptor, StratI, ReactJ);
            fp = [obj.Dir fn];
        end

        % Functions to retrieve M9 Bayesian Sequential Updating (BSU)
        % variables for current model
        % - y/n this is BSU run
        function out = M9seq(obj)
            out = obj.iM9seq(obj.currentModelIdx);
        end
        % - output/input CSV file
        %   - can be written to during non-sequential M9 runs to create 
        %     list of locations that ran
        %   - amended and sorted during KL calculations
        %   - read to control BSU
        function out = M9seqCSVfile(obj)
            out = obj.iM9seqCSVfile{obj.currentModelIdx};
        end
        % - list of M9-specific parameters (hard-coded above)
        function out = AsymptomaticParas(obj)
            out = obj.iAsymptomaticParas{obj.currentModelIdx};
        end
        % - identifier for these BSU analyses
        function out = M9seqStr(obj)
            out = obj.iM9seqStr{obj.currentModelIdx};
        end
        % - table with location info
        function out = M9locTable(obj)
            out = table(obj.Lvloc(1), ...
                        obj.Lvloc(2), ...
                        obj.Lvloc(3), ...
                        {obj.LocStr}, ...
                        'VariableNames', {'Lv1loc','Lv2loc','Lv3loc','LocStr'});
        end
    end
end

