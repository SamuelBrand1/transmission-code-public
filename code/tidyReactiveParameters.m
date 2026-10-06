function ReactiveParameters = tidyReactiveParameters(ReactiveParameters,ProjStrat,Data,Paras,VCWgt,TargetDie,MachineSetting) %% add at-risk
%     if ReactiveParameters.ReactiveCoverage ~= VCwgt
%         reduction = GetVCReductionPct(Paras,VCWgt,TargetDie,MachineSetting);
%         adjusted_reduction = ReactiveParameters.ReactiveCoverage/VCwgt * reduction;
%         ReactiveParameters.ReactiveTargetDie = GetTargetDie(adjusted_reduction,ReactiveParameters.ReactiveTargetFreq,Paras.TrapCycle,Paras);
%     else
%         ReactiveParameters.ReactiveTargetDie = ProjStrat.TargetDie;
%     end

    delimiter = "_";
    sub_delimiter = ":";

    if isfield(ReactiveParameters,'RyearAS')
        RyearAS = ReactiveParameters.RyearAS;
    else
        RyearAS = ReactiveParameters.Ryear;
    end

    if ~isfield(ReactiveParameters,'RyearPS')
        if isfield(ReactiveParameters,'Ryear')
            ReactiveParameters.RyearPS = ReactiveParameters.Ryear;
        else
            ReactiveParameters.RyearPS = ReactiveParameters.RyearAS;
        end
    end

    % Comment from Sam: There seem to be two different versions of what
    % RVCtiming should be. Either the 'withOS'/'afterOS' that was used for
    % Uganda, and the version that is being used for the acozi analysis(?)
    % where it contains the number of cases and number of years. I'm
    % splitting this up into separate parameters.
    if isfield(ReactiveParameters,'RVCtiming')
        if isnumeric(ReactiveParameters.RVCtiming) && length(ReactiveParameters.RVCtiming) == 2
            ReactiveParameters.num_cases_RVC_trigger = ReactiveParameters.RVCtiming(1);
            ReactiveParameters.num_years_RVC_trigger = ReactiveParameters.RVCtiming(2);
            ReactiveParameters.RVCtiming = 'independent';
        elseif strcmp(ReactiveParameters.RVCtiming,'independent') 
            if ~(isfield(ReactiveParameters,'num_cases_RVC_trigger') && isfield(ReactiveParameters,'num_years_RVC_trigger'))
                error("RVCtiming is 'independent' but at least one of num_cases_RVC_trigger or num_years_RVC_trigger is unset. Please set both of these so that RVC can know when to trigger")
            end
            % Otherwise we're good
        elseif ~ismember(ReactiveParameters.RVCtiming,{'withOS','withRS','withOS_multiRVC','withRS_multiRVC','none'})
            error("I don't understand what's happening in RVCtiming. It should be one of: 'none', 'withOS', 'withRS', 'withOS_multiRVC', 'withRS_multiRVC', or a vector of two numbers [a b] to trigger after {a} cases in {b} consective (calendar) years")
        end
    end


    % This could be improved in the future reasonably easily to allow
    % partial use of AsStrat followed by an override, but for now it's all
    % or nothing

    if strcmp(string(ReactiveParameters.ReactiveASnum),"AsStrat")
        ReactiveASnum = strcat(string(ProjStrat.NewASyear),sub_delimiter,string(ProjStrat.NewASnum));
    else
        ReactiveASnum = string(split(string(ReactiveParameters.ReactiveASnum),delimiter));
    end

    ReactiveASnumYear = -Inf(size(ReactiveASnum));
    ReactiveASnumSize = zeros(size(ReactiveASnum));

    for i = 1:length(ReactiveASnum)
        if i == 1 && count(ReactiveASnum(i),sub_delimiter) == 0
            year = -Inf();
            num = ReactiveASnum(i);
        elseif count(ReactiveASnum(i),sub_delimiter) == 1
            year_and_num = split(ReactiveASnum(i),sub_delimiter);
            year = str2double(year_and_num(1));
            num = year_and_num(2);
            if (i == 1 && year > RyearAS)
                error(strcat("Every ",delimiter,"-separated element except the first of ReactiveASnum should not contain a minimum year greater than RyearAS. Either specify no minimum year (leave out everything before '",sub_delimiter,"') or choose a year before RyearAS. If you are using 'AsStrat', then check NewASyear"))
            end
        else
            error(strcat("Every ",delimiter,"-separated element except the first of ReactiveASnum should contain exactly one '",sub_delimiter,"'. The first element may contain none"));
        end
        switch num
            case 'mean'
                num = Data.MeanPeopleScreened;
            case 'max'
                num = Data.MaxPeopleScreened;
            case 'intensified'
                num = Data.IntensifiedPeopleScreened;
            case 'off'
                num = 0;
            case 'stop'
                num = 0;
            otherwise 
                if contains(num, 'atrisk') 
                    lis = split(num, '+');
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
                    num = as;
                elseif contains(num, '%') % percentage 'x%'
                    pct = ProjStrat.NewASnum{end};
                    num = round(0.01 * str2double(pct(1 : end - 1)) * Data.N_H * Data.PopGrowth ^ (Fitted.Years(end - 2 - Data.DeltaGapYear) - Data.PopSizeYear));
                elseif isnumeric(num) 
                    % No need to do anything
                elseif ~isnan(str2double(num))
                    num = str2double(num);
                else
                    error("I couldn't understand a number in ReactiveASnum")
                end
        end

        ReactiveASnumYear(i) = year;
        ReactiveASnumSize(i) = num;
    end
    ReactiveParameters.ReactiveASnumYear = ReactiveASnumYear;
    ReactiveParameters.ReactiveASnumSize = ReactiveASnumSize;


    if strcmp(string(ReactiveParameters.ReactiveASstrat),"AsStrat")
        ReactiveASstrat = strcat(string(ProjStrat.NewASyear),sub_delimiter,string(ProjStrat.NewASstrat));
    else
        ReactiveASstrat = string(split(string(ReactiveParameters.ReactiveASstrat),delimiter));
    end

    ReactiveASstratYear = -Inf(size(ReactiveASstrat));
    ReactiveASstratStrat = strings(size(ReactiveASstrat));

    for i = 1:length(ReactiveASstrat)
        if i == 1 && count(ReactiveASstrat(i),sub_delimiter) == 0
            year = -Inf();
            strat = ReactiveASstrat(i);
        elseif count(ReactiveASstrat(i),sub_delimiter) == 1
            year_and_strat = split(ReactiveASstrat(i),sub_delimiter);
            year = str2double(year_and_strat(1));
            strat = year_and_strat(2);
            if (i == 1 && year > RyearAS)
                error(strcat("Every ",delimiter,"-separated element except the first of ReactiveASstrat should not contain a minimum year greater than RyearAS. Either specify no minimum year (leave out everything before '",sub_delimiter,"') or choose a year before RyearAS. If you are using 'AsStrat', then check NewASyear"))
            end
        else
            error(strcat("Every ",delimiter,"-separated element except the first of ReactiveASstrat should contain exactly one '",sub_delimiter,"'. The first element may contain none"));
        end

        ReactiveASstratYear(i) = year;
        ReactiveASstratStrat(i) = strat;
    end
    ReactiveParameters.ReactiveASstratYear = ReactiveASstratYear;
    ReactiveParameters.ReactiveASstratStrat = ReactiveASstratStrat;





    if strcmp(string(ReactiveParameters.OneoffASnum),"AsStrat")
        OneoffASnum = strcat(string(ProjStrat.NewASyear),sub_delimiter,string(ProjStrat.NewASnum));
    else
        OneoffASnum = string(split(string(ReactiveParameters.OneoffASnum),delimiter));
    end

    OneoffASnumYear = -Inf(size(OneoffASnum));
    OneoffASnumSize = zeros(size(OneoffASnum));

    for i = 1:length(OneoffASnum)
        if i == 1 && count(OneoffASnum(i),sub_delimiter) == 0
            year = -Inf();
            num = OneoffASnum(i);
        elseif count(OneoffASnum(i),sub_delimiter) == 1
            year_and_num = split(OneoffASnum(i),sub_delimiter);
            year = str2double(year_and_num(1));
            num = year_and_num(2);
            if (i == 1 && year > RyearAS)
                error(strcat("Every ",delimiter,"-separated element except the first of OneoffASnum should not contain a minimum year greater than RyearAS. Either specify no minimum year (leave out everything before '",sub_delimiter,"') or choose a year before RyearAS. If you are using 'AsStrat', then check NewASyear"))
            end
        else
            error(strcat("Every ",delimiter,"-separated element except the first of OneoffASnum should contain exactly one '",sub_delimiter,"'. The first element may contain none"));
        end
        switch num
            case 'mean'
                num = Data.MeanPeopleScreened;
            case 'max'
                num = Data.MaxPeopleScreened;
            case 'intensified'
                num = Data.IntensifiedPeopleScreened;
            case 'off'
                num = 0;
            case 'stop'
                num = 0;
            otherwise 
                if contains(num, '%') % percentage 'x%'
                    pct = ProjStrat.NewASnum{end};
                    num = round(0.01 * str2double(pct(1 : end - 1)) * Data.N_H * Data.PopGrowth ^ (Fitted.Years(end - 2 - Data.DeltaGapYear) - Data.PopSizeYear));
                elseif isnumeric(num) 
                    % No need to do anything
                elseif ~isnan(str2double(num))
                    num = str2double(num);
                else
                    error("I couldn't understand a number in OneoffASnum")
                end
        end

        OneoffASnumYear(i) = year;
        OneoffASnumSize(i) = num;
    end
    ReactiveParameters.OneoffASnumYear = OneoffASnumYear;
    ReactiveParameters.OneoffASnumSize = OneoffASnumSize;


    if strcmp(string(ReactiveParameters.OneoffASstrat),"AsStrat")
        OneoffASstrat = strcat(string(ProjStrat.NewASyear),sub_delimiter,string(ProjStrat.NewASstrat));
    else
        OneoffASstrat = string(split(string(ReactiveParameters.OneoffASstrat),delimiter));
    end

    OneoffASstratYear = -Inf(size(OneoffASstrat));
    OneoffASstratStrat = strings(size(OneoffASstrat));

    for i = 1:length(OneoffASstrat)
        if i == 1 && count(OneoffASstrat(i),sub_delimiter) == 0
            year = -Inf();
            strat = OneoffASstrat(i);
        elseif count(OneoffASstrat(i),sub_delimiter) == 1
            year_and_strat = split(OneoffASstrat(i),sub_delimiter);
            year = str2double(year_and_strat(1));
            strat = year_and_strat(2);
            if (i == 1 && year > RyearAS)
                error(strcat("Every ",delimiter,"-separated element except the first of OneoffASstrat should not contain a minimum year greater than RyearAS. Either specify no minimum year (leave out everything before '",sub_delimiter,"') or choose a year before RyearAS. If you are using 'AsStrat', then check NewASyear"))
            end
        else
            error(strcat("Every ",delimiter,"-separated element except the first of OneoffASstrat should contain exactly one '",sub_delimiter,"'. The first element may contain none"));
        end

        OneoffASstratYear(i) = year;
        OneoffASstratStrat(i) = strat;
    end
    ReactiveParameters.OneoffASstratYear = OneoffASstratYear;
    ReactiveParameters.OneoffASstratStrat = OneoffASstratStrat;



end