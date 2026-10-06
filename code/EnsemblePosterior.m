%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                               %
%   This function creates an ensemble model posterior file based on
%      -  pre-existing posterior parameter samples from MCMC  (Posterior*.mat)
%      -  model evidence (stored in the Posterior*.mat files)
%                                                                                                               %
%   Inputs:                                                                                                     %
%       locFittedPar - a table containing location-specific fitted parameters for all models in the ensemble    %
%       Wrapper - structure containing settings from Wrapper file                                               %
%       RunInfo - an object of class RunInformation                                  %
%                                                                                                               %
%   Output file:                                                                                          %
%       Posterior*Ens*.mat - a file containing posteriors selected based on model evidence
%
%   Output:
%       Modified RunInformation object
%                                                                                                               %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function RunInfo = EnsemblePosterior(locFittedPar, locFixedPar, InterventionParameters, RunInfo)
    % Do we want to do create a new ensemble posterior?
    %  - Does the ensemble posterior already exist?
    EnsPosteriorExists = isfile(RunInfo.FitFilePath('Posterior'));
    %  - Would we want to overwrite it?
    OverWrite = RunInfo.CreateEnsemblePosterior < 0;

    % Make sure we're going to choose a +ve number of posterior samples!
    % - this is just because we allow a -ve input to control overwriting
    SizeOfEnsemblePosterior = abs(RunInfo.CreateEnsemblePosterior);

    % If we have an ensemble posterior file *and*
    % we are not going to overwrite it, exit function
    if EnsPosteriorExists
        matObj = matfile(RunInfo.FitFilePath('Posterior'));
        [nSamples,~] = size(matObj.Posterior);
        clear matObj;
        if OverWrite
            fprintf('\n** EnsemblePosterior **\n Existing file %s\n with %s samples will be overwritten.\n\n',...
                 RunInfo.FitFilePath('Posterior'), num2str(nSamples))
        else
            fprintf('\n** EnsemblePosterior **\n File %s exists\n with %s samples. No new ensemble will be created.\n\n',...
                 RunInfo.FitFilePath('Posterior'), num2str(nSamples))
            return
        end
    else
        fprintf('\n** EnsemblePosterior **\n New file %s\n with %s samples will be created.\n\n',...
             RunInfo.FitFilePath('Posterior'), num2str(SizeOfEnsemblePosterior))
    end

    %% From this point, we are creating a new ensemble posterior

    % create a timestamp for this new run
    tstamp = timestamp();

    %%% Compute model probabilities and draw ensemble posterior
    Model = RunInfo.Model(1:RunInfo.NumModel);
    NumModel = RunInfo.NumModel;
    EnsFittedNames = {};
    EnsLogEvid = repmat(-Inf, NumModel, 1);

    EnsName = RunInfo.Model{RunInfo.EnsModelIdx};

    in_ensemble = {};
    Fitted = struct;
    Constrained = struct;
    MissingPosteriorFile = false(1, NumModel);
    have_dir_prior = false;
    for m = 1:NumModel
        M = RunInfo.Model{m};

        % Which parameters are expected to have been fitted in this ensemble?
        this_model = locFittedPar.Notation((strcmp(locFittedPar.Model,'All')| ...
                                            contains(locFittedPar.Model,M)) & ...
                                           ~strcmp(locFittedPar.Distribution,'Delta') & ...
                                           ~strcmp(locFittedPar.Distribution,'Constraint'))';
        % Specific to k1...k4 population group fitting
        %  - should not be triggered if Dirichlet prior is used for k
        if any(strcmp(this_model, 'k1') | strcmp(this_model, 'k2') | ...
               strcmp(this_model, 'k3') | strcmp(this_model, 'k4'))
            % find constrained parameter
            fit = locFittedPar.Notation((strcmp(locFittedPar.Model,'All')| ...
                                         contains(locFittedPar.Model,M)) & ...
                                        ismember(locFittedPar.Notation,{'k1','k2','k3','k4'}) & ...
                                        strcmp(locFittedPar.Distribution,'Beta'))';
            con = locFittedPar.Notation{(strcmp(locFittedPar.Model,'All')| ...
                                         contains(locFittedPar.Model,M)) & ...
                                        ismember(locFittedPar.Notation,{'k1','k2','k3','k4'}) & ...
                                        strcmp(locFittedPar.Distribution,'Constraint')};
            Constrained.k.(M) = struct();
            Constrained.k.(M).fit = fit;
            Constrained.k.(M).con = con;
            Constrained.k.Initial = [1,0,0,0];
        end

        
        % Dirichlet priors used in this model? Should still work if we 
        % have more than just 'k'
        dir_parms = locFittedPar((strcmp(locFittedPar.Model,'All')| ...
                                  contains(locFittedPar.Model,M))& ...
                                  strcmp(locFittedPar.Distribution,'Dirichlet'),{'Notation','Parameters','Initial'});
        n_dir_parms = size(dir_parms,1);
        have_dir_prior = have_dir_prior | n_dir_parms > 0 ;
        if n_dir_parms > 0 % Store "sub-variables" that will be in the Posterior file
            for i = 1:n_dir_parms
                dir_var = dir_parms.Notation{i};
                l = length(dir_parms.Parameters{i});
                subvars = cell(1,l);
                for j = 1:l % the constrained parameter won't be in file 
                    subvars{j} = [dir_var num2str(j)];
                end
                active = find(dir_parms.Parameters{i} ~= 0);
                subvars = subvars(active);
                Constrained.(dir_var).(M) = struct('fit',{subvars(1:(end-1))}, ...
                                                   'con',{subvars{end}});
                % remove parameter and append "sub-variables" from list
                this_model = [this_model(~strcmp(this_model,dir_var)), subvars(1:(end-1))];
                Constrained.(dir_var).Initial = zeros(1,l);
                Constrained.(dir_var).Initial(1) = 1;
            end
        end

        in_ensemble = [in_ensemble, this_model];
        Fitted.(M) = sort(this_model);

        % Is Posterior* file present for this model?
        %    - required for posterior samples and model evidence
        RunInfo.currentModelIdx = m;
        postFP = RunInfo.FitFilePath('Posterior');
        MissingPosteriorFile(m) = ~isfile(postFP);
    end

    RunInfo.currentModelIdx = RunInfo.EnsModelIdx;
    in_ensemble = sort(unique(in_ensemble));
    Fitted.(EnsName) = in_ensemble;
    clear('this_model', 'in_ensemble', 'dir_parms', 'dir_var');

    DeltaValues = locFittedPar(strcmp(locFittedPar.Distribution,'Delta')& ...
                               ~strcmp(locFittedPar.Model,'All'), ...
                               {'Notation','Model','Initial'});
    if have_dir_prior
        dir_var = fieldnames(Constrained);
        for i = 1:length(dir_var)
            DeltaValues = [DeltaValues; ...
                           table(cellstr([repelem(dir_var{i},length(Constrained.(dir_var{i}).Initial)-1,1), num2str((1:length(Constrained.(dir_var{i}).Initial)-1)')]), ...
                                 repelem({'All'},length(Constrained.(dir_var{i}).Initial)-1,1), ...
                                 num2cell(Constrained.(dir_var{i}).Initial(1:(end-1))'), ...
                                 'VariableNames', {'Notation', 'Model', 'Initial'})];
        end
    end

    baseMsg = 'Posterior file missing for model(s) :';
    baseMsgL = size(baseMsg,2);
    Msg = char(baseMsgL+(3*NumModel));
    if any(MissingPosteriorFile)
        Msg(1:baseMsgL) = baseMsg;
        lMsg = baseMsgL;
        Mi = find(MissingPosteriorFile);
        for i = 1:length(Mi)
            Msg((lMsg+1):(lMsg+3)) = [' ',Model{Mi(i)}];
            lMsg = lMsg+3;
        end
        error(Msg)
    end

    % In Posterior file, check :
    %      a. that MCMC ran; and
    %      b. model evidence is present
    %    and store model evidence and number of posterior samples
    MissingModelEvidence = false(1, NumModel);
    MCMCstatus = cell(NumModel,1);
    nPosteriorSamples = zeros(1, NumModel);
    conv_cut_off = 1.05; % chain convergence sut-off value
    ess_cut_off = 1000; % default will be reset below whenever possible
    for m = 1 : NumModel
        RunInfo.currentModelIdx = m;
        postFP = RunInfo.FitFilePath('Posterior');
        P = load(postFP);
        % Posterior
        if istable(P.Posterior) 
            MCMCstatus{m} = 'Ran';
            nPosteriorSamples(m) = size(P.Posterior,1);
            EnsFittedNames = unique([EnsFittedNames, P.Posterior.Properties.VariableNames]);
            ess_cut_off = nPosteriorSamples(m)*0.5;
            % MCMC diagnostics
            diagnostics = Read_Diagnostics(RunInfo);
            if diagnostics.convergence_diagnostic > conv_cut_off
                MCMCstatus{m} = 'Not converged';
            elseif diagnostics.effective_sample_size < ess_cut_off
                MCMCstatus{m} = 'Low ESS';
            end
        else
            MCMCstatus{m} = P.Posterior;
        end
        % Model evidence
        if isfield(P, 'Evidence')
            EnsLogEvid(m) = P.Evidence.logModelEvidence;
        else
            MissingModelEvidence(m) = true;
        end
    end
    RunInfo.currentModelIdx = RunInfo.EnsModelIdx;
    EnsFittedNames = EnsFittedNames(~strcmp(EnsFittedNames,'NegLogLikelihood'));
    MCMCran = strcmp(MCMCstatus, 'Ran')';
    baseMsg = 'MCMC ran, but there is no model evidence for model(s) :';
    baseMsgL = size(baseMsg,2);
    Msg = char(baseMsgL+(3*NumModel));
    if any(MissingModelEvidence & MCMCran)
        Msg(1:baseMsgL) = baseMsg;
        lMsg = baseMsgL;
        Mi = find(MissingModelEvidence & MCMCran);
        for i = 1:length(Mi)
            Msg((lMsg+1):(lMsg+3)) = [' ', Model{Mi(i)}];
            lMsg = lMsg+3;
        end
        error(Msg)
    end

    baseMsg = 'The following models are excluded from the ensemble because chains did not converge for :';
    baseMsgL = size(baseMsg,2);
    Msg = char(baseMsgL+(3*NumModel));
    NotConverged = strcmp(MCMCstatus,'Not converged');
    if any(NotConverged)
        Msg(1:baseMsgL) = baseMsg;
        lMsg = baseMsgL;
        Mi = find(NotConverged);
        for i = 1:length(Mi)
            Msg((lMsg+1):(lMsg+3)) = [' ', Model{Mi(i)}];
            lMsg = lMsg+3;
        end
        warning(Msg)
    end

    baseMsg = 'The following models are excluded from the ensemble because they have low ESS :';
    baseMsgL = size(baseMsg,2);
    Msg = char(baseMsgL+(3*NumModel));
    LowESS = strcmp(MCMCstatus,'Low ESS');
    if any(NotConverged)
        Msg(1:baseMsgL) = baseMsg;
        lMsg = baseMsgL;
        Mi = find(NotConverged);
        for i = 1:length(Mi)
            Msg((lMsg+1):(lMsg+3)) = [' ', Model{Mi(i)}];
            lMsg = lMsg+3;
        end
        warning(Msg)
    end

    
    % Three functional alternatives:
    %  1. Only 1 model ran ===> no real ensembling to do, but need to
    %     ensure all variables are present
    %  2. >1 model ran ===> ensemble the combination that ran
    %     (not forced to be all models ran - set prob to zero for models
    %      that were not run)
    %  3. No models ran (eg no data, no transmission)

    if sum(MCMCran) ~= 0 % There are files to ensemble
        % Find the combination of models that ran
        ModelIdxes = find(MCMCran);
        nM = length(ModelIdxes);

        if nM == 1 % "special" case - just 1 Posterior from MCMC
            EnsProb = zeros(size(EnsLogEvid));
            EnsProb(ModelIdxes(1)) = 1;
            ModelPosteriors = zeros(size(EnsLogEvid));
            ModelPosteriors(ModelIdxes(1)) = nPosteriorSamples(ModelIdxes(1));
        else % Actual ensemble can be created
            % Probability of sample coming from each model
            EnsProb = exp(EnsLogEvid - logsumexp(EnsLogEvid)); % sum should be v. close to 1
            EnsProb = EnsProb/sum(EnsProb);                    % ensure sums to one
            % Ensure we don't ask for more samples than are available from
            % any Posterior file
            ModelPosteriors = mnrnd(SizeOfEnsemblePosterior, EnsProb);
            if any(ModelPosteriors > nPosteriorSamples)
                % We want too many samples from a single model
                % - reduce SizeOfEnsemblePosterior
                SizeOfEnsemblePosterior = min(nPosteriorSamples(nPosteriorSamples ~= 0));
                ModelPosteriors = mnrnd(SizeOfEnsemblePosterior, EnsProb);
                fprintf('INFO: too many samples required from a single model\n  ==> fell back to creating an ensemble posterior with %s rows\n', num2str(SizeOfEnsemblePosterior));
            end
        end

        Posterior = [];
        SourcePostID = [];
        SourceModel = {};
        for m = 1:nM
            ModelIdx = ModelIdxes(m);
            RunInfo.currentModelIdx = ModelIdx;
            M = RunInfo.Model{ModelIdx};
            POST = load(RunInfo.FitFilePath('Posterior'));
            % Select rows for ensemble
            PostID = sort(datasample(1:nPosteriorSamples(ModelIdx), ModelPosteriors(ModelIdx), 'Replace', false)');
            PostModel = repelem(RunInfo.Model(ModelIdx), ModelPosteriors(ModelIdx), 1);            
            %
            % split posterior into the Adaptive MCMC fitted parameters and
            % other variables (GS parameters - active_neg_* - and NegLL
            RHScols = strcmp(POST.Posterior.Properties.VariableNames,'NegLogLikelihood') | ...
                         startsWith(POST.Posterior.Properties.VariableNames,'active_neg_');
            RHSvar = POST.Posterior.Properties.VariableNames(RHScols);
            PostRHS = POST.Posterior(PostID,RHSvar);
            LHSvar = POST.Posterior.Properties.VariableNames(~RHScols);
            PostLHS = POST.Posterior(PostID,LHSvar);
            % Check that the variables estimated by the adaptive MCMC are
            % the same as those deduced from the FittedParameters table
            fv = Fitted.(M);
            fv = fv(~startsWith(fv,'active_neg_'));
            if length(LHSvar) == length(fv)
                if ~all(strcmp(sort(LHSvar), sort(fv)))
                    error('Mismatch between fitted variables as found in Posterior file and deduced from FittedParameters table')
                end
            else
                error('Mismatch between number of fitted variables as found in Posterior file and deduced from FittedParameters table')
            end
            % Create missing parameters needed for this ensemble
            fve = Fitted.(EnsName);
            fve = fve(~startsWith(fve,'active_neg_'));
            if length(fv) < length(fve)
                % which variables are not present
                present = false(size(fve));
                for i = 1:length(fve)
                    present(i) = any(strcmp(LHSvar, fve{i}));
                end
                absent = fve(~present);
                % ...fill them in
                M = RunInfo.Model{ModelIdx};
                for i = 1:length(absent)
                    inits = DeltaValues.Initial(strcmp(DeltaValues.Notation,absent{i}));
                    if length(inits) ~= 1
                        error("EnsemblePsoterior : refer to Ron, his logic is wrong, this shouldn't happen!")
                    end
                    value = DeltaValues.Initial{strcmp(DeltaValues.Notation,absent{i})};
                    PostLHS.(absent{i}) = repelem(value, size(PostLHS,1), 1);
                end
            end
            % If constrained parameter is to be included in Posterior
            % file, generate it's value
            ConsParms = fieldnames(Constrained);
            if length(ConsParms) ~= 0
                for i = 1:length(ConsParms)
                    if isfield(Constrained.(ConsParms{i}),M)
                        cons = Constrained.(ConsParms{i}).(M).con;
                        fit = Constrained.(ConsParms{i}).(M).fit;
                        if any(strcmp(PostLHS.Properties.VariableNames,cons)) % constrained will be in Posterior (nb k4 won't)
                            PostLHS.(cons)(:) = 1;
                            for j = 1:length(fit)
                                PostLHS.(cons) = PostLHS.(cons)- PostLHS.(fit{j});
                            end
                        end
                    end
                end
            end
            PostLHS = PostLHS(:,fve); %order columns
            Posterior = [Posterior; [PostLHS, PostRHS]]; % append to ensemble posterior
            SourcePostID = [SourcePostID; PostID];
            SourceModel = [SourceModel; PostModel];
        end
        RunInfo.currentModelIdx = RunInfo.EnsModelIdx;

        
        EnsembleInfo.logModelEvidence =EnsLogEvid;
        EnsembleInfo.MCMCstatus = MCMCstatus;
        EnsembleInfo.EnsProbability = EnsProb;
        EnsembleInfo.nPosteriors = ModelPosteriors;
        EnsembleInfo.timestamp = tstamp.string;
        
        save(RunInfo.FitFilePath('Posterior'), 'Posterior', 'EnsembleInfo', 'SourceModel', 'SourcePostID');
        
    else % No models ran in this location

        dnr_msgs = unique(MCMCstatus);
        dnr_message = dnr_msgs{1};
        Posterior = deal(dnr_message);             
        EnsembleInfo = deal(dnr_message);             
        SourceModel = deal(dnr_message);             
        SourcePostID = deal(dnr_message);             
        save(RunInfo.FitFilePath('Posterior'), 'Posterior', 'EnsembleInfo', 'SourceModel', 'SourcePostID');

    end
end
