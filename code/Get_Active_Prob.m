%
% Calculate the probability of finding a case with active screening
% for a given year of interest (YoI)
function [active_prob, Disp_act] = Get_Active_Prob(YoIidx, Data, Paras, ProjStrat)
    YoI=Paras.ActiveNeg.Year(YoIidx);
    aneg = Data.N_H * (Data.PopGrowth^double(Data.PopSizeYear - YoI)) * (Paras.k1 + Paras.k2);
    Paras.(Paras.ActiveNeg.Notation{YoIidx}) = aneg * 0.25;
    Data.ActiveNeg(Paras.ActiveNeg.YearIdx(YoIidx)) = aneg * 0.25;
    scr = GetScaledScreening(Data.ActivePos+Data.ActiveNeg, Data.ModelYears, Paras.ScreeningBeforeData,...
                             Paras.ScreeningCapacity, Data.PopGrowth, Data.N_H, Data.PopSizeYear, Paras);
    % limit Data to year of interest or earlier
    in_MST = floor(scr.ModelScreeningTime) <= YoI;
    in_Y  = floor(Data.Years) <= YoI; 
    Data.ModelScreeningTime  = scr.ModelScreeningTime(in_MST);
    Data.ModelScreeningFreq  = scr.ModelScreeningFreq(in_MST);
    Data.ModelPeopleScreened = scr.ModelPeopleScreened(in_MST);
    
    Data.ModelYears = Data.ModelYears(floor(Data.ModelYears) <= YoI);
    Data.ActiveD1 = Data.ActiveD1(in_Y);
    Data.ActiveD2 = Data.ActiveD2(in_Y);
    Data.ActiveDNa = Data.ActiveDNa(in_Y);
    Data.ActivePos = Data.ActivePos(in_Y);
    Data.ActiveNeg = Data.ActiveNeg(in_Y);
    Data.PassiveD1 = Data.PassiveD1(in_Y);
    Data.PassiveD2 = Data.PassiveD2(in_Y);
    Data.PassiveDNa = Data.PassiveDNa(in_Y);
    Data.PeopleScreened = Data.ActivePos(in_Y)+Data.ActiveNeg(in_Y);
    Data.Years = Data.Years(Data.Years <= YoI);
    % 2 lines added REC 20201030
    Paras.death = (1-Paras.u) * Paras.gamma_H;
    Paras.effcy = 1;

    % add eta_H_pre_rapid and gamma_H_pre_rapid to Paras
    if Paras.d_rapid ~= Inf && ismember('eta_H_amp', Paras.FittedNames)
        if ismember('d_change', Paras.FittedNames) % fitted d_change
            Paras.eta_H_pre_rapid = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.eta_H;
            Paras.gamma_H_pre_rapid = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.gamma_H;
        elseif ismember('d_steep', Paras.FittedNames) % fixed d_change and fitted d_steep (e.g. Kongo Central)
            Paras.eta_H_pre_rapid = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.eta_H;
            Paras.gamma_H_pre_rapid = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.gamma_H;
        else % fixed d_change and d_steep
            Paras.eta_H_pre_rapid = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.eta_H;
            Paras.gamma_H_pre_rapid = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.d_rapid - Paras.d_change)))) .* Paras.gamma_H;
        end
    else
        Paras.eta_H_pre_rapid = Paras.eta_H;
        Paras.gamma_H_pre_rapid = Paras.gamma_H;
    end

    % add eta_H_pre_PPS and gamma_H_pre_PPS to Paras
    if Paras.PPSstart ~= 0 && strcmp(Paras.PPSlevel, 'fitted') && ismember('b_eta_H_PPS', Paras.FittedNames) && ismember('eta_H_amp', Paras.FittedNames)
        if ismember('d_change', Paras.FittedNames) % fitted d_change
            Paras.eta_H_pre_PPS = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep .* (Paras.PPSstart - Paras.d_change)))) .* Paras.eta_H;
            Paras.gamma_H_pre_PPS = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep .* (Paras.PPSstart - Paras.d_change)))) .* Paras.gamma_H;
        elseif ismember('d_steep', Paras.FittedNames) % fixed d_change and fitted d_steep (e.g. Kongo Central)
            Paras.eta_H_pre_PPS = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.eta_H;
            Paras.gamma_H_pre_PPS = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.gamma_H;
        else % fixed d_change and d_steep
            Paras.eta_H_pre_PPS = (1 + Paras.eta_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.eta_H;
            Paras.gamma_H_pre_PPS = (1 + Paras.gamma_H_amp ./ (1 + exp(-Paras.d_steep * (Paras.PPSstart - Paras.d_change)))) .* Paras.gamma_H;
        end
    else
        Paras.eta_H_pre_PPS = Paras.eta_H;
        Paras.gamma_H_pre_PPS = Paras.gamma_H;
    end
    %
    % Get initial conditions
    [meff, ICs] = GetEndemicEq(Data.N_H, Paras);
    %
    % Run model forward to YoI from ICs
    try
        [Classes, Aggregate] = ODEHATmodel(meff, ICs, Data, Paras, ProjStrat);
        %
        active_prob = (Aggregate.ActiveM1(end) + Aggregate.ActiveM2(end) + Aggregate.ActiveMFP(end)) * (Data.PopGrowth ^ double(Data.Years(end) - Data.PopSizeYear)) / Data.PeopleScreened(end);
        %
        %Deals with changing FP proportion over time and therefore impacts overdispersion
        ProbTP = (Aggregate.ActiveM1(end) + Aggregate.ActiveM2(end)) /...
            (Aggregate.ActiveM1(end) + Aggregate.ActiveM2(end) + Aggregate.ActiveMFP(end));
        %if ProbTP < 10^(-4)
        %    ProbTP = 0;
        %end  
        % Convert over-dispersion: kappa to rho
        Disp_act = Paras.get_rho_act(Paras, Data.PeopleScreened(end));
        % and allow for different over-dispersion in AS FP (Tweek for FP in overdispersion)
        Disp_act = Disp_act*ProbTP ; %need to discuss disp_act is currenlty 1e-3; 
           % if Disp_act == 0
           %    save('Disp_act_zero.mat','Aggregate','Paras','ProbTP','Data');
           % end
    catch ME
        active_prob = Inf;
        Disp_act = Inf;
        %save(['err', Data.FileStr, Data.LocStr, Data.IDStr, '.mat'], 'meff', 'ICs', 'Data', 'Paras', 'ProjStrat');
        %rethrow(ME)
    end
 
end
