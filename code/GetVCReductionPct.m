
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                                               %
%   This code computes VC reduction percentage from TargetDie in posterior                                      %
%                                                                                                               %
%   Inputs:                                                                                                     %
%       Paras - structure containing location-specific parameters (fixed, fitted and intervention parameters)   %
%       VCwgt - double containing value of VC weights defined in Data.m                                         %
%       TargetDie - vector containing posterior values of fitted TargetDie                                      %
%       MachineSetting - structure containing parameters to control parcluster                                  %
%                                                                                                               %
%   Outputs:                                                                                                    %
%       ReductionPct - tsetse reductions for estimated TargetDie posteriors                                     %
%                                                                                                               %                                                                                                               %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function ReductionPct = GetVCReductionPct(Paras, VCwgt, TargetDie, MachineSetting)
    NumPosterior = length(TargetDie);
    ReductionPct = zeros(NumPosterior, 1);
    ODEoptions = odeset('NonNegative', 1:3, 'RelTol', 1e-8, 'AbsTol', 1e-8);
                
    % run model with no intervention to find the equilibrium populations
%     T_equilibrium = 20 * 365;
%     IC0 = ones(1,3);
%     Paras.TargetDie = 0;
%     [~, p0] = ode45(@TsetseDyn, [0 T_equilibrium], IC0, ODEoptions, Paras);
%     N_V = sum(p0(end,2:3));
                
    % rescale initial condition and K to N_V=100
    Paras.k_V = 100 * Paras.mu_V / (Paras.xi_V^2 * Paras.p_survive * (Paras.p_survive * Paras.B_V / Paras.mu_V - 1));
    IC = 100 * [Paras.mu_V / (Paras.xi_V * Paras.p_survive) (Paras.mu_V / (Paras.mu_V + Paras.alpha)) (Paras.alpha/(Paras.mu_V + Paras.alpha))];
    %Paras.k_V = Paras.k_V * 100 / N_V;
    %IC = p0(end,:) * 100 / N_V;
    
    if strcmp(MachineSetting.Type, 'cluster') 
        pc = parcluster;  %('local');
        pc.NumWorkers = MachineSetting.NumWorkers;
        pc.JobStorageLocation = MachineSetting.JobStorageLocation;
        parpool(pc);
    end

    if strcmp(MachineSetting.Type, 'series') 
        for p = 1 : NumPosterior
            Paraz(p) = Paras;
            Paraz(p).TargetDie = TargetDie(p);
                    
            [~, pop] = ode45(@TsetseDyn, [0 Paraz(p).TrapCycle], IC, ODEoptions, Paraz(p));
            ReductionPct(p) = 100 - sum(pop(end,2:3));
        end
    else
        parfor p = 1 : NumPosterior
            Paraz(p) = Paras;
            Paraz(p).TargetDie = TargetDie(p);

            [~, pop] = ode45(@TsetseDyn, [0 Paraz(p).TrapCycle], IC, ODEoptions, Paraz(p));
            ReductionPct(p) = 100 - sum(pop(end,2:3));
        end
    end
    if strcmp(MachineSetting.Type, 'cluster')
        delete(gcp('nocreate'));
    end
    clear Paraz pc;
    
    ReductionPct = round(ReductionPct / VCwgt, 2);
end

function dPop = TsetseDyn(t, pop, parameter)
    if parameter.TargetDie==0
        f_T = 0;
    else
        f_T = parameter.TargetDie * (1 - 1/(1+exp(-25/365*(mod(t,365/parameter.TargetFreq)-0.35*365))));
    end
    
    dPop = zeros(3,1);
    P_V = pop(1);
    S_V = pop(2);
    G_V = pop(3);
    N_V = S_V + G_V;

    % Pupa
    dPop(1) = parameter.B_V * N_V - (parameter.xi_V + P_V/parameter.k_V) * P_V;

    % Teneral (feed twice as fast as other adults)
    dPop(2) = parameter.xi_V * parameter.p_survive * P_V - parameter.alpha * S_V - parameter.mu_V * S_V;

    % Non-teneral
    dPop(3)= parameter.alpha * (1 - f_T) * S_V - parameter.alpha * f_T * G_V - parameter.mu_V * G_V;
    
end
