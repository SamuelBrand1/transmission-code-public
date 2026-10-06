% Approximate the log of the model evidence - can be used for Bayes Factors
% 
% Uses importance sampling as in Touloupou et al, with a gaussian mixture
% defence distribution
%                                                                         
%   Inputs: 
%       RunInfo  - RunInformation object
%       Data - structure containing historical data of the location      
%       Paras - structure containing parameter values                
%       CstrParas - structure containing constrained parameters                                                 %
%       NumImpSamples - number of importance sampling samples to take     
%
%   Outputs are saved to a file
function  Evidence(RunInfo, NumImpSamples, Data, Paras, CstrParas, FittedPrior, ProjStrat, MachineSetting)
    if strcmp(MachineSetting.Type, 'cluster')
        pc = parcluster;  %('local');
        pc.NumWorkers = MachineSetting.NumWorkers;
        pc.JobStorageLocation = MachineSetting.JobStorageLocation;
    end
    % Load posteriors...
    load(RunInfo.FitFilePath('Posterior'), 'Posterior'); % load Posterior table only
    Posterior = removevars(Posterior, 'NegLogLikelihood');
    ParameterNames = Posterior.Properties.VariableNames;
    NumFittedParas = length(ParameterNames);
    NumPriors = length(FittedPrior);
    PosteriorArray = table2array(Posterior);
    PosteriorStored = PosteriorArray;

    % Find active_neg_CCYY columns
    ANcols = find(startsWith(ParameterNames,'active_neg_'));
    for i = 1:length(ANcols)
        % Are any of them zero?
        zeroAN = PosteriorArray(:,ANcols(i)) == 0;
        if any(zeroAN) % if so, set to 1 (to avoid log(0))
            PosteriorArray(zeroAN,ANcols(i)) = 1;
        end
    end

    % set RNG seed based on clock
    rng(sum(datevec(datetime('now'))));

    % Transform the posterior samples
    fprintf('Transform, centre and scale posterior samples %s\n', datetime())
    lbound = zeros(NumFittedParas,1);
    ubound = zeros(NumFittedParas,1);
    transformation = cell(NumFittedParas,1);
    % transform to +/-Inf range
    for i = 1 : NumFittedParas
        ParaInfo = FittedPrior.(ParameterNames{i}); % {[Lower, Upper], Distribution, Parameters}
        lb = ParaInfo{1}(1);
        ub = ParaInfo{1}(2);
        % remove bounds on parameter space
        %  if lb is -Inf, assume ub is Inf too >> don't transform
        %  else if ub is Inf, shift and log
        %       or shift, scale and logit
        if ~isinf(lb)
            if isinf(ub)
                PosteriorArray(:,i) = log(PosteriorArray(:,i)-lb);
                transformation{i} = 'log';
            else
                PosteriorArray(:,i) = logit((PosteriorArray(:,i) - lb) / (ub - lb));
                transformation{i} = 'logit';
            end
        else
            transformation{i} = 'identity';
        end
        lbound(i) = lb;
        ubound(i) = ub;
    end
    % centre and scale - possibly make regularization more 'even' across parameters
    centres = mean(PosteriorArray);
    scaling = std(PosteriorArray);
    PosteriorArray = (PosteriorArray - centres) ./ scaling;
    
    fprintf('GMM fitting %s\n', datetime())
    % GMM fitting settings
    fitgm_settings = struct('options', statset('MaxIter',500),...
        'maxComp', NumFittedParas*2,...
        'regValue', 0.01,...
        'nRepl', 20);
    % select number of GMM components using AIC
    AIC = zeros(1,fitgm_settings.maxComp);
    GMModels = cell(1,fitgm_settings.maxComp);
    if strcmp(MachineSetting.Type, 'cluster')
        parpool(pc);
    end
    fitgm_settingz(1:fitgm_settings.maxComp) = fitgm_settings;
    [PosteriorArrayz{1:fitgm_settings.maxComp}] = deal(PosteriorArray);
    if strcmp(MachineSetting.Type, 'series')
        for k = 1:fitgm_settings.maxComp
            GMModels{k} = fitgmdist(PosteriorArrayz{k}, k,...
                'Options', fitgm_settingz(k).options,...
                'RegularizationValue', fitgm_settingz(k).regValue,...
                'Replicates', fitgm_settingz(k).nRepl);
            AIC(k)= GMModels{k}.AIC;
        end
    else
        parfor k = 1:fitgm_settings.maxComp
            GMModels{k} = fitgmdist(PosteriorArrayz{k}, k,...
                'Options', fitgm_settingz(k).options,...
                'RegularizationValue', fitgm_settingz(k).regValue,...
                'Replicates', fitgm_settingz(k).nRepl);
            AIC(k)= GMModels{k}.AIC;
        end
    end
    if strcmp(MachineSetting.Type, 'cluster')
        delete(gcp('nocreate'));
    end
    clear fitgm_settingz PosteriorArrayz;
    [~,nDists] = min(AIC);
    GMM = GMModels{nDists};

    % defence mixture
    p_from_gmm = 0.95;
    p_from_prior = 1 - p_from_gmm;
    %nIS = 0;
    %q = zeros(1, NumImpSamples);
    
    n_from_gmm = binornd(NumImpSamples, p_from_gmm);
    gmm_sample_size = n_from_gmm*2;
    n_from_prior = NumImpSamples - n_from_gmm;
    %-------------------------------------------------------------
    %   Sample from GMM fitted to joint posterior distribution
    %-------------------------------------------------------------
    fprintf('Sample from GMM %s\n', datetime())
    n_valid_gmm_samples = 0;
    GMMSamples = zeros(n_from_gmm, NumFittedParas);
    GMMSamplesY = zeros(n_from_gmm, NumFittedParas);
    GMMSamplesNegLogPostProb = zeros(n_from_gmm, 1);


    % Storage for Get_log_Prob calls
    newGMMSamplesNegLogPostProb = zeros(gmm_sample_size, 1);
    Paraz(1:gmm_sample_size) = struct(Paras);
    [CstrParaz{1:gmm_sample_size}] = deal(CstrParas);
    Dataz(1:gmm_sample_size) = struct(Data);
    FittedPriorz(1:gmm_sample_size) = struct(FittedPrior);
    while n_valid_gmm_samples < n_from_gmm
        newGMMSamples = random(GMM, gmm_sample_size); % sample p from GMM
        newGMMSamplesY = (newGMMSamples .* scaling) + centres;
        % transform GMM samples to original parameter scale
        for i = 1 : NumFittedParas
            lb = lbound(i);
            ub = ubound(i);
            switch transformation{i}
                case 'log'
                    newGMMSamplesY(:,i) = exp(newGMMSamplesY(:,i))+lb;
                case 'logit'
                    newGMMSamplesY(:,i) = (invlogit(newGMMSamplesY(:,i))*(ub-lb))+lb;
                case 'identity'
                    newGMMSamplesY(:,i) = newGMMSamplesY(:,i);
            end               
        end
        if strcmp(MachineSetting.Type, 'cluster')
            parpool(pc);
        end
        if strcmp(MachineSetting.Type, 'series')
            for iSample = 1:gmm_sample_size %Calculate log-posterior for samples
                newGMMSamplesNegLogPostProb(iSample) = Get_log_Prob(Dataz(iSample), Paraz(iSample), ...
                    ParameterNames, newGMMSamplesY(iSample,:), FittedPriorz(iSample), ...
                    CstrParaz{iSample}, ProjStrat);
            end
        else
            parfor iSample = 1:gmm_sample_size %Calculate log-posterior for samples
                newGMMSamplesNegLogPostProb(iSample) = Get_log_Prob(Dataz(iSample), Paraz(iSample), ...
                    ParameterNames, newGMMSamplesY(iSample,:), FittedPriorz(iSample), ...
                    CstrParaz{iSample}, ProjStrat);
            end
        end
        
        if strcmp(MachineSetting.Type, 'cluster')
            delete(gcp('nocreate'));
        end
        validp = ~isinf(newGMMSamplesNegLogPostProb);
        add_from = n_valid_gmm_samples+1;
        n_new_valid = sum(validp);
        n_valid_gmm_samples = n_valid_gmm_samples + n_new_valid;
        add_to = min([n_valid_gmm_samples, n_from_gmm]);
        if n_valid_gmm_samples <= n_from_gmm
            n_add = n_new_valid;
        else
            n_add = n_new_valid - (n_valid_gmm_samples - n_from_gmm);
        end
        vGMM = find(validp == 1);
        vGMM = vGMM(1:n_add);
        GMMSamples(add_from:add_to,:) = newGMMSamples(vGMM,:);
        GMMSamplesY(add_from:add_to,:) = newGMMSamplesY(vGMM,:);
        GMMSamplesNegLogPostProb(add_from:add_to,:) = newGMMSamplesNegLogPostProb(vGMM,:);
    end
    clear Paraz CstrParaz Dataz FittedPriorz;
    %--------------------------------------
    %   Sample from prior distributions
    %--------------------------------------
    fprintf('Sample from priors %s\n', datetime())
    [PriorSamplesY, PriorSamplesNegLogPostProb, prior_sample_size, n_valid_prior_samples] = ...
        sample_from_priors(NumFittedParas, Data, Paras, CstrParas, ...
        FittedPrior, ParameterNames, ProjStrat, n_from_prior, MachineSetting); % sample 1-p from priors...
    % ...put onto -Inf to Inf scale...
    PriorSamples = PriorSamplesY;
    for i = 1 : NumFittedParas
        switch transformation{i}
            case 'log'
                PriorSamples(:,i) = log(PriorSamples(:,i) - lbound(i));
            case 'logit'
                PriorSamples(:,i) = logit((PriorSamples(:,i) - lbound(i)) / (ubound(i) - lbound(i)));
            case 'identity'
            otherwise
                error('Unidentified transformation in Evidence function');
        end
    end
    % ...and centre and scale as for incoming posterior parameter samples
    PriorSamples = (PriorSamples - centres) ./ scaling;

    ImpSamplesX = [GMMSamples; PriorSamples]; % defence mixture samples on X scale
    ImpSamplesY = [GMMSamplesY; PriorSamplesY]; % original scale samples
    NegLogPostProb = [GMMSamplesNegLogPostProb; PriorSamplesNegLogPostProb];
    % ...calculate jacobian
    fprintf('Calculate jacobian %s\n', datetime())
    log_jacobian = zeros(NumImpSamples, 1);
    ljiv = struct();
    for i = 1 : NumFittedParas
        lb = lbound(i);
        ub = ubound(i);
        switch transformation{i}
            case 'log'
                lji = log(ones(NumImpSamples, 1)) - ...
                          log((ImpSamplesY(:,i)-repmat(lb, NumImpSamples, 1)));
            case 'logit'
                lji1 = log(ones(NumImpSamples, 1)) - ...
                          log(ImpSamplesY(:,i)-repmat(lb, NumImpSamples, 1));
                lji2 = log(ones(NumImpSamples, 1)) - ...
                          log(repmat(ub,NumImpSamples, 1)-ImpSamplesY(:,i));
                lji = logsumexp([lji1, lji2], 2);
            case 'identity'
                lji = zeros(NumImpSamples, 1);
        end
        ljiv.(ParameterNames{i}) = lji;
        log_jacobian = log_jacobian + lji - log(scaling(i));
    end
    
    % log defence mixture probability of Importance Samples
    % GMM probabilities...
    % ...scaled for (1) sample rejection, and (2) p_from_gmm contribution 
    %    to defence mixture
    fprintf('Log GMM probs %s\n', datetime())
    log_gmm_prob_X = log(pdf(GMM, ImpSamplesX));
    % defence mixture weight for GMM probabilities
    log_p_from_gmm = log(p_from_gmm);
    % log proportion of GMM samples that were valid
    log_gmm_scaling = log(n_valid_gmm_samples/gmm_sample_size);
    % Scaling to account for (1) Jacobian transformation,
    %  (2) p_from_prior contribution to defence mixture, and
    %  (3) rejection of samples outside parameter space
    log_gmm_prob = log_gmm_prob_X + log_jacobian + log_p_from_gmm - log_gmm_scaling;
    % Prior probabilities...
    fprintf('Log prior probs %s\n', datetime())
    neg_log_prior_prob = get_neg_log_prior_prob(ImpSamplesY, NumImpSamples,...
        NumPriors, FittedPrior, ParameterNames);
    % Defence mixture weight for prior probabilities
    log_p_from_prior = log(p_from_prior);
    % Scaling to account for (1) rejection of samples from prior on MV
    % constraints and (2) p_from_prior contribution to defence mixture
    log_prior_scaling = log(n_valid_prior_samples/prior_sample_size);
    % Reinstated the log_prior_scaling 20230905
    log_prior_prob = -neg_log_prior_prob + log_p_from_prior - log_prior_scaling;
    % ...combine
    log_def_mix_prob = logsumexp([log_gmm_prob, log_prior_prob], 2);

    q = -NegLogPostProb - log_def_mix_prob;
    LogModelEvidence = logsumexp(q) - log(NumImpSamples);
    Log10ModelEvidence = LogModelEvidence * log10(exp(1));
%    LogVarModelEvidence = log(var(exp(q))) - log(NumImpSamples);
    fprintf('Saving %s\n', datetime())
    % output
    tstamp = timestamp();
    Evidence = struct('logModelEvidence', LogModelEvidence, ...
                      'log10ModelEvidence', Log10ModelEvidence, ...
                      'timestamp', tstamp.string);
    post = load(RunInfo.FitFilePath('Posterior'));
    post.Evidence = Evidence; %create (or overwrite existing) model evidence in post
    save(RunInfo.FitFilePath('Posterior'), '-struct', 'post');

%     save(RunInfo.FitFilePath('Evidence'),...
%         'ParameterNames', 'ImpSamplesY', 'GMMSamples', 'ImpSamplesX',...
%         'PriorSamples', 'log_gmm_prob', 'log_prior_prob', 'log_def_mix_prob',...
%         'NegLogPostProb', 'LogModelEvidence', 'Log10ModelEvidence',... % 'LogVarModelEvidence',...
%         'scaling', 'centres', 'GMM', 'PosteriorStored', 'FittedPrior',...
%         'Data', 'Paras', 'CstrParas', 'ProjStrat','neg_log_prior_prob', 'log_p_from_prior',...
%         'log_prior_scaling', 'log_gmm_prob_X', 'log_jacobian', 'log_p_from_gmm',...
%         'log_gmm_scaling', 'n_from_gmm', 'n_from_prior', ... %'mu', 'Sigma', ... %);
%         'n_valid_gmm_samples', 'gmm_sample_size', 'n_valid_prior_samples', 'prior_sample_size', 'ljiv');
end
   
function logitp = logit(p)
    logitp = log(p) - log(1-p);
end
    
function p = invlogit(logitp)
    p = exp(logitp) ./ (exp(logitp) + 1);
    p(isinf(logitp) & logitp < 0) = 0;
    p(isinf(logitp) & logitp > 0) = 1;
end

function [vsmpls, nlpp, nTotal, nKeep] = sample_from_priors(NumFittedParas, Data, ...
                                      Paras, CstrParas, FittedPrior, ...
                                      fitted_para_names, ProjStrat, nFromPrior, MachineSetting)
    if strcmp(MachineSetting.Type, 'cluster')
        pc = parcluster;  %('local');
        pc.NumWorkers = MachineSetting.NumWorkers;
        pc.JobStorageLocation = MachineSetting.JobStorageLocation;
    end
    d=length(FittedPrior.PriorList);
    nTotal = 0;
    nKeep = 0;
    nFromPrior2 = nFromPrior*2;
    smpls = zeros(nFromPrior2,NumFittedParas);
    vsmpls = zeros(nFromPrior,NumFittedParas);
    nlpp = zeros(nFromPrior, 1);
    nlpp2 = zeros(nFromPrior2, 1);

    Paraz(1:nFromPrior2) = struct(Paras);
    [CstrParaz{1:nFromPrior2}] = deal(CstrParas);
    Dataz(1:nFromPrior2) = struct(Data);
    FittedPriorz(1:nFromPrior2) = struct(FittedPrior);
    while nKeep < nFromPrior
        for ii = 1 : d
            if ~strcmp(FittedPrior.PriorList{ii},'Asymp')
                i = find(strcmp(FittedPrior.PriorList{ii},fitted_para_names));
                %ParaInfo = FittedPrior.(fitted_para_names{i}); % {[Lower, Upper], Distribution, Parameters}
                ParaInfo = FittedPrior.(FittedPrior.PriorList{ii}); % {[Lower, Upper], Distribution, Parameters}
            else
                ParaInfo = FittedPrior.Asymp; % {[Lower, Upper], Distribution, Parameters}
            end
            fprintf('Current prior %s %s\n', FittedPrior.PriorList{ii}, ParaInfo{2})
            switch ParaInfo{2} 
                case 'Gamma_shifted'
                    k = ParaInfo{3}(1);
                    theta = ParaInfo{3}(2);
                    shift = ParaInfo{1}(1);
                    smpls(:,i) = gamrnd(k, theta, nFromPrior2, 1)+shift;
    
                case 'Beta'
                    a=ParaInfo{3}(1);
                    b=ParaInfo{3}(2);
                    smpls(:,i) = betarnd(a, b, nFromPrior2, 1);
    
                case 'Beta_shifted' %shifted and scaled prior (eg for specificity)
                    a=ParaInfo{3}(1);
                    b=ParaInfo{3}(2);
                    lb = ParaInfo{1}(1);
                    ub = ParaInfo{1}(2);
                    smpls(:,i) = (betarnd(a, b, nFromPrior2, 1)*(ub-lb))+lb;
    
                case 'Exp_shifted' %shifted exponential prior (eg for R0, starting at 1)
                    lambda = ParaInfo{3}(1);
                    lb = ParaInfo{1}(1);
                    smpls(:,i) = exprnd(1/lambda, nFromPrior2, 1)+lb;
    
                case 'NegBinomial' %negative binomial prior
                    r = ParaInfo{3}(1);
                    p = ParaInfo{3}(2);
                    smpls(:,i) = nbinrnd(r, p, nFromPrior2, 1);
    
                case 'Geometric' %Geometric prior
                    p = ParaInfo{3}(1);
                    smpls(:,i) = geornd(p, nFromPrior2, 1);
    
                case 'Flat'
                    lb = ParaInfo{1}(1);
                    ub = ParaInfo{1}(2);
                    smpls(:,i) = (rand(nFromPrior2, 1) * (ub - lb)) + lb;

                case 'GMM'
                    j = zeros(1,FittedPrior.GMMprior.Nvar);
                    for jj = 1:FittedPrior.GMMprior.Nvar
                        j(jj) = find(strcmp(FittedPrior.GMMprior.ParameterNames{jj},fitted_para_names));
                    end
                    % choose from Guassian distributions
                    from_each = mnrnd(nFromPrior2,FittedPrior.GMMprior.CompProp);
                    gmm_smpls = zeros(nFromPrior2,FittedPrior.GMMprior.Nvar);
                    s = 1;
                    for k = 1:FittedPrior.GMMprior.Ncomp
                        gmm_smpls(s:(s+from_each(k)-1),:) = mvnrnd(FittedPrior.GMMprior.mu(k,:),FittedPrior.GMMprior.Sigma(:,:,k),from_each(k));
                        s = s + from_each(k);
                    end
                    for jj = 1:FittedPrior.GMMprior.Nvar
                        smpls(:,j(jj)) = gmm_smpls(:,jj);
                    end

                case 'Dirichlet'
                    % number of variables in simplex
                    dirvar = FittedPrior.PriorList{ii};
                    n = FittedPrior.DirichletPrior.(dirvar).nFitted;
                    % parameters for Dirichlet distribution
                    p = FittedPrior.DirichletPrior.(dirvar).PriorParameters;
                    % names of variables in simplex
                    nm = FittedPrior.DirichletPrior.(dirvar).FittedNames;
                    j = zeros(1,n-1);
                    for jj = 1:n-1
                        j(jj) = find(strcmp(nm{jj}, fitted_para_names));
                    end
                    % Dirichlet random variables can be sampled using a
                    % gamma rng and then normalising the output:
                    dir_smpls = gamrnd(repmat(p, nFromPrior2, 1), 1, nFromPrior2, n);
                    dir_smpls = dir_smpls ./ repmat(sum(dir_smpls,2),1,n);
                    % map Dirichlet samples to correct columns in smpls
                    for jj = 1:n-1
                        smpls(:,j(jj)) = dir_smpls(:,jj);
                    end
  
                otherwise
                    error('Unrecognised prior distribution in Evidence > sample_from_priors\nDistribution: %s\nParameter: %s\n',...
                          ParaInfo{2}, FittedPrior.PriorList{ii});
            end
        end
        % ANpos = startsWith(fitted_para_names,'active_neg_')';
        % Find active_neg_CCYY columns

        if strcmp(MachineSetting.Type, 'cluster')
            parpool(pc);
        end
        if strcmp(MachineSetting.Type, 'series')
            for iSample = 1:nFromPrior2 %Calculate log-posterior for samples
                nlpp2(iSample) = Get_log_Prob(Dataz(iSample), Paraz(iSample), ...
                    fitted_para_names, smpls(iSample,:), FittedPriorz(iSample), ...
                    CstrParaz{iSample}, ProjStrat);
            end
        else
            parfor iSample = 1:nFromPrior2 %Calculate log-posterior for samples
                nlpp2(iSample) = Get_log_Prob(Dataz(iSample), Paraz(iSample), ...
                    fitted_para_names, smpls(iSample,:), FittedPriorz(iSample), ...
                    CstrParaz{iSample}, ProjStrat);
            end
        end
        
        if strcmp(MachineSetting.Type, 'cluster')
            delete(gcp('nocreate'));
        end
        validp = ~isinf(nlpp2);
        ANcols = find(startsWith(fitted_para_names,'active_neg_'));
        for i = 1:length(ANcols)
            % Are any of the samples zero?
            zeroAN = smpls(:,ANcols(i)) == 0;
            if any(zeroAN) % if so, reject
                validp(zeroAN) = false;
            end
        end
%         for j = 1:nFromPrior2
%             % Test parameter samples against constraints
%             %validp(j) = validate_parameters(Data, Paras, CstrParas, fitted_para_names, smpls(j,:), FittedPrior);
%             % ...and check that no number of negative active test samples
%             % are equal to 0
%             validp(j) = max([validp(j),(smpls(j,:) == 0)*ANpos == 0]);
%         end
        nTotal = nTotal + nFromPrior2;
        mKeep = sum(validp);
        mKeep2 = mKeep;
        if nKeep + mKeep > nFromPrior
            mKeep = nFromPrior-nKeep;
        end
        toKeep = find(validp == 1);
        vsmpls((nKeep+1):(nKeep+mKeep),:) = smpls(toKeep(1:mKeep),:);
        nlpp((nKeep+1):(nKeep+mKeep)) = nlpp2(toKeep(1:mKeep));
        nKeep = nKeep + mKeep2;
    end
    clear Dataz Paraz CstrParaz FittedPriorz;
end


function neg_log_Prob = get_neg_log_prior_prob(Samples, nSamples, NumPriors, FittedPrior, fitted_para_names)
    neg_log_Prob = zeros(nSamples, 1);
    for i = 1 : NumPriors
        ParaInfo = FittedPrior.(FittedPrior.PriorList{i}); % {[Lower, Upper], Distribution, Parameters}
        switch ParaInfo{2}
            case 'Gamma_shifted'
                j = find(strcmp(FittedPrior.PriorList{i},fitted_para_names));
                smpls = Samples(:,j);
                k = ParaInfo{3}(1);
                theta = ParaInfo{3}(2);
                shift = ParaInfo{1}(1);
                neg_log_Prob_gamma = -(k-1) * log(smpls - shift) + (smpls - shift) / theta + k * log(theta) + gammaln(k);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_gamma;
                
            case 'Beta'
                j = find(strcmp(FittedPrior.PriorList{i},fitted_para_names));
                smpls = Samples(:,j);
                a=ParaInfo{3}(1);
                b=ParaInfo{3}(2);
                neg_log_Prob_beta = -(a-1) * log(smpls) - (b-1) * log(1 - smpls) + betaln(a,b);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_beta;
            
            case 'Beta_shifted' %shifted and scaled prior (eg for specificity)
                j = find(strcmp(FittedPrior.PriorList{i},fitted_para_names));
                smpls = Samples(:,j);
                a=ParaInfo{3}(1);
                b=ParaInfo{3}(2);
                lb = ParaInfo{1}(1);
                ub = ParaInfo{1}(2);
                para01 = (smpls - lb) / (ub - lb);
                neg_log_Prob_beta = -(a-1) * log(para01) - (b-1) * log(1 - para01) + betaln(a,b) - log(ub - lb);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_beta;

            case 'Exp_shifted' %shifted exponential prior (eg for R0, starting at 1)
                j = find(strcmp(FittedPrior.PriorList{i},fitted_para_names));
                smpls = Samples(:,j);
                lambda = ParaInfo{3}(1);
                lb = ParaInfo{1}(1);
                neg_log_Prob_exp =  -log(lambda) + (lambda * (smpls - lb));
                neg_log_Prob = neg_log_Prob + neg_log_Prob_exp;
                
            case 'NegBinomial' %negative binomial prior (eg for number of negative active tests when screening number is absent)
                j = find(strcmp(FittedPrior.PriorList{i},fitted_para_names));
                smpls = Samples(:,j);
                r = ParaInfo{3}(1);
                p = ParaInfo{3}(2);
                f = smpls;
                neg_log_Prob_nbin = -gammaln(r + f) + gammaln(r) + gammaln(f + 1) - (r * log(p)) - (f * log(1 - p));
                neg_log_Prob = neg_log_Prob + neg_log_Prob_nbin;

            case 'Geometric' %Geometric prior (eg for number of negative active tests when screening number is absent)
                j = find(strcmp(FittedPrior.PriorList{i},fitted_para_names));
                smpls = Samples(:,j);
                lambda = ParaInfo{3}(1);
                f = smpls;
                neg_log_Prob_geom = -f*log(1-lambda)-log(lambda);
                neg_log_Prob = neg_log_Prob + neg_log_Prob_geom;
                
            case 'GMM' % M9 BSU : GMM prior for aymptomatic human infection parameters
                asympParas = zeros(nSamples,FittedPrior.GMMprior.Nvar);
                for j = 1:FittedPrior.GMMprior.Nvar
                    k = find(strcmp(FittedPrior.GMMprior.ParameterNames{j},fitted_para_names));
                    asympParas(:,j) = Samples(:,k);
                end
                neg_log_Prob_GMM = zeros(nSamples,1);
                for j = 1:nSamples
                    neg_log_Prob_GMM(j) = Get_NegLogGMMpriorProb(asympParas(j,:), FittedPrior.GMMprior);
                end
                neg_log_Prob = neg_log_Prob + neg_log_Prob_GMM;

            case 'Dirichlet' % prior for simplex variables such as k
                dp = FittedPrior.DirichletPrior.(FittedPrior.PriorList{i});
                dirichParas = zeros(1,dp.nFitted);
                for j = 1:dp.nFitted
                    dirichParas(j) = Paras.(dp.FittedNames{j});
                end
                neg_log_Prob_dirich = sum(gammaln(dp.PriorParameters)) - gammaln(sum(dp.PriorParameters)) - (dp.PriorParameters-1)*log(dirichParas)';
                neg_log_Prob = neg_log_Prob + neg_log_Prob_dirich;
                
            otherwise
                error('Unrecognised prior distribution in Evidence > get_neg_log_prior_prob\nDistribution: %s\nParameter: %s\n',...
                      ParaInfo{2}, fitted_para_names{i});
                
        end
    end
end
