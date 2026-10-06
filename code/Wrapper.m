function Wrapper(a,b)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                       %
%   This is the wrapper to run Warwick HAT model on your local machine                                  %
%                                                                                                       %
%   Inputs:                                                                                             %
%       Cloc - a string in the format of ALPHA-3 country codes                                          %
%       Lv1loc - an integer, province/district/focus index for DRC/CIV,GIN,TCD/UGA                      %
%       Lv2loc - an integer, health zone/county index for DRC/UGA                                       %
%       Lv3loc - an integer, health area index for DRC                                                  %
%       Model - a cell array containing the model indices                                               %
%       EndCaseStr - A string representing the final year of case data                                  %
%       EndScrStr - A string representing the final year of screening data                              %
%       ParaStr - The name of the relevant Paras file                                                   %
%       StratDefStr - The name of the relevant StratDef file                                            %
%       MinimumData - an integer indicating the minimum requirement in Data                             %
%       RunMCMC - an integer determining to run MCMC (1 - from scratch, 2 - re-adapt, or                %
%                 3 - additional sampling from posterior) or no MCMC (0)                                %
%       RunPostProcessor - 1 (run PostProcessor) or 0 (do not run PostProcessor)                        %
%       RunEvidence - Run the model evidence step in preparation for ensembling                         %
%       CreateEnsPosterior - Create an ensemble posterior from the existing posteriors. See below.      %
%       RunEnsProjection - an integer controlling whether to run projections or select from             %
%                          pre-existing model-specific projections. See below.                          %
%       RunProjection - an integer denoting the number of realizations used in Projection               %
%       StratMin - an integer denoting the first strategy simulated in (Ensemble) Projection            %
%       RunSamples - an integer denoting the number of samples from ODE                                 %
%       RunReactive - a boolean determining to run Reactive or not                                      %
%       RunCFS - a cell array determining to run specific CounterFactual scenarios or not               %
%       MachineSetting - structure containing parameters to control parcluster                          %
%       StochasticModelOptions - a structure containing options for StochasticHATmodel                  %
%                                                                                                       %
%   Note: (1) Data.mat stored in ../Data/$Cloc$EndCaseStr[$EndScrStr]/ or subdirectory is required      %
%         (2) Paras_$Cloc$EndCaseStr[$EndScrStr]_$ParaStr.mat in current directory is required          %
%         (3) StratDef_$Cloc$EndCaseStr[$EndScrStr]_$StratDefStr.mat in current directory is required   %
%                                                                                                       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Cloc = 'GIN'; % options: 'CIV', 'DRC', 'GIN', 'TCD', 'UGA'
Lv1loc = a; % set as 0 if a country level run is desired
Lv2loc = 0; % set as 0 if a province level run is desired
Lv3loc = 0; % set as 0 if a heath zone level run is desired
% Model : use {'M4', 'M7'} for multiple models, these will be looped
% through *unless* an ensemble model option is selected, in which case
% they will be used to indicate the models in the ensemble 
% eg {'M4', 'M7'} will create EnsM4M7
Model = {'M1','M2','M3','M4','M5','M6','M7','M8','M9'};  %{'M4','M7'}; % 
EndCaseStr = '24b';
EndScrStr = '25';
ParaStr = '20251030-Fitting_and_CFS_paper';  %'20250702-Fitting_and_CFS_paper';
StratDefStr = '20251030-Fitting_and_CFS_paper';  %'20250721-Fitting_and_CFS_paper';
MinimumData = 10; % minimum data needed to run MCMC and Projection
% MCMC running option
%  0 - no MCMC
%  1 - run from scratch
%  2 - re-adapt using the across chain pooled covariance matrix as the starting point
%  3 - continue with extra sampling
RunMCMC = 0; % options: 1(run MCMC), and 0
MCMCOptions = struct('n_chains',2); % see RunInformation.m for all options that can be set here
RunPostProcessor = 0; % options: 1 (run PostProcessor) or 0 (do not run PostProcessor)
RunEvidence = 0; % 0: do not run, or any +ve integer for number of samples to use (10k seems good)
% CreateEnsPosterior:
% 0           - skip (can still do ensemble projections if already exists)
% +ve integer - number of posterior samples, only if Ensemble posterior does
%               not already exist
% -ve integer - absolute value is number of posterior samples, forces overwriting
%               of any pre-existing ensemble posterior
CreateEnsPosterior = 0;
% RunEnsProjection
% 0 - no
% 1 - run new projections using existing ensemble posterior
% 2 - create ensemble projections by selecting from pre-existing individual
%     model projections and pre-existing ensemble posterior
RunEnsProjection = 1; % options: 0 (no), 1 (run projections) or 2 (take from existing projection results)
RunProjection = 20; % options: any positive integer(number of realizations for Projection) and 0(skip)
StratMin = 1; % options: any positive integer (first strategy to run in the expanded Strategy table; 1 for new simulation)
RunSamples = 1; % options: any positive integer (number of samples per realisation, usually 5 for deterministic code and must be 1 for stochastic code) or 0 (no sampling)
RunStochasticRealisations = 10; % options: any positive integer (number of stochastic realisations per parameter set) or 0 (deterministic ODE code)
RunReactive = 0; % options: 1(run all reactive strategies) and 0
RunCFS = {{'0'},{'1'},{'2'},{'3'}}; % options: {'0'} for actual, {'1'} for no vector control, {'2'} for no passive improvement, {'1', '2'} for no vector control and no passive improvement
MachineSetting.Type = 'series'; % 'local' (use a local parpool), 'cluster' (use settings for the cluster), or 'series' (disable parallelisation).
MachineSetting.NumWorkers = 2; % This only has effect on MachineSetting.Type=='cluster'
MachineSetting.JobStorageLocation = 'tmp'; % strcat('tmp/', getenv('SLURM_JOB_ID')); % This only has effect on MachineSetting.Type=='cluster'
StochasticModelOptions.tau = 1; % Time step for the tau-leaps in StochasticHATmodel
StochasticModelOptions.legacy_annual_passive_values = false; %
StochasticModelOptions.base_salt = int32(10); % A base random seed used for reproducible stochastic simulations. Must be an int32.
StochasticModelOptions.reproducible_method = true; % Whether or not the reproducible stochastic method is used


fprintf([Cloc, '(', num2str(Lv1loc), ', ', num2str(Lv2loc), ', ', num2str(Lv3loc), ') simulation starts at ', char(datetime('now','Format','d-MMM-y HH:mm:ss')), '\n'])
Run(Cloc, Lv1loc, Lv2loc, Lv3loc, Model, EndCaseStr, EndScrStr, ParaStr, ...
    StratDefStr, MinimumData, RunMCMC, MCMCOptions, RunPostProcessor, RunEvidence, CreateEnsPosterior, ...
    RunEnsProjection, RunProjection, StratMin, RunSamples, RunStochasticRealisations, ...
    RunReactive, RunCFS{b}, MachineSetting, StochasticModelOptions)
fprintf([Cloc, '(', num2str(Lv1loc), ', ', num2str(Lv2loc), ', ', num2str(Lv3loc), ') simulation ended successfully at ', char(datetime('now','Format','d-MMM-y HH:mm:ss')), '\n'])
