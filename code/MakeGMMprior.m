% Fit a Guassian Mixture Model to a set of multivariate posterior samples
%  - for use as a multivariate prior in M9 Bayesian Sequential Updating.
% 
%   Inputs: 
%       prevRunInfo, currentRunInfo  - RunInformation objects for the
%          previous and current locations
% 
%   Outputs are saved to a file in the current locations results directory
function  MakeGMMprior(prevRunInfo, currentRunInfo, MachineSetting)
    if strcmp(MachineSetting.Type, 'cluster')
        pc = parcluster;  %('local');
        pc.NumWorkers = MachineSetting.NumWorkers;
        pc.JobStorageLocation = MachineSetting.JobStorageLocation;
    end
    %
    % Get information on priors of M9-specific parameters for this location
    if exist(prevRunInfo.ParasFile, 'file') == 2 % .mat file
        Paras = load(prevRunInfo.ParasFile);        
        % FittedParameters for current location...
        locFittedPar = cell2table(cell(0, width(Paras.FittedParameters)), ...
            'VariableNames', Paras.FittedParameters.Properties.VariableNames);
        % work from most-local to least-local area name
        for i = 1:length(prevRunInfo.names)
            % Keep line if 1) Location matches current level, and
            %              2) parameter hasn't been matched at a more local level.
            choose = (strcmp(Paras.FittedParameters.Location, prevRunInfo.names{i}) .* ...
                ~ismember(Paras.FittedParameters.Notation, ...
                char(locFittedPar.Notation))) == 1;
            locFittedPar = [locFittedPar; Paras.FittedParameters(choose,:)];
        end
        % ...limit to M9
        locFittedPar= locFittedPar(contains(locFittedPar.Model, {'All', 'M9'}),:);
        % ...limit to M9-specific parameters
        choose = false(size(locFittedPar,1));
        for i = 1:size(locFittedPar,1)
            choose(i) = any(strcmp(locFittedPar.Notation{i}, prevRunInfo.AsymptomaticParas));
        end
        locFittedPar = locFittedPar(choose,:);
        AsympParas = prevRunInfo.AsymptomaticParas;
        % extract information on priors
        for i=1:length(AsympParas)
            FittedPrior.(AsympParas{i}) = ...
                {[locFittedPar.Lower(i) locFittedPar.Upper(i)], ...
                  locFittedPar.Distribution{i}, locFittedPar.Parameters{i}};
        end 
    else
        error(['Unable to find ', prevRunInfo.ParasFile])
    end

    % Load posteriors...
    load(prevRunInfo.FitFilePath('Posterior'), 'Posterior'); % load Posterior table only
    % Restrict to M9-specific fitted parameters
    Posterior = Posterior(:,prevRunInfo.AsymptomaticParas);
    ParameterNames = Posterior.Properties.VariableNames;
    NumFittedParas = length(ParameterNames);
    PosteriorArray = table2array(Posterior);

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
%     % centre and scale - possibly make regularization more 'even' across parameters
     centres = mean(PosteriorArray);
     scaling = std(PosteriorArray);
     PosteriorArray = (PosteriorArray - centres) ./ scaling;
    
    fprintf('GMM fitting %s\n', datetime())
    % GMM fitting settings
    fitgm_settings = struct('options', statset('MaxIter',500),...
        'maxComp', NumFittedParas*2,'regValue', 0.001,...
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

    N = NumFittedParas;
    post = table2array(Posterior);
    prior = struct('Nvar',GMM.NumVariables, ...
        'ParameterNames', {ParameterNames}, ...
        'Ncomp',GMM.NumComponents, ...
        'CompProp',GMM.ComponentProportion, ...
        'mu', GMM.mu, 'Sigma', GMM.Sigma, ... %'posterior', post, ...
        'lbound', lbound, 'ubound', ubound, ...
        'centres', centres, 'scaling', scaling, ...
        'transformation', {transformation});
    %save(currentRunInfo.FitFilePath('GMMprior'),'GMM', 'centres', 'scaling', 'transformation', 'Posterior', 'ParameterNames', 'N', 'ubound', 'lbound');
    save(currentRunInfo.FitFilePath('GMMprior'), '-struct', 'prior');
end
   
function logitp = logit(p)
    logitp = log(p) - log(1-p);
end
    
function p = invlogit(logitp)
    p = exp(logitp) ./ (exp(logitp) + 1);
    p(isinf(logitp) & logitp < 0) = 0;
    p(isinf(logitp) & logitp > 0) = 1;
end