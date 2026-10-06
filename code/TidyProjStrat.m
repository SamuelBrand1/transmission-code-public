function ProjStrat = TidyProjStrat(ProjStrat)
    if ~(isa(ProjStrat.NewASyear,"double"))
        if isa(ProjStrat.NewASyear,"cell")
            ProjStrat.NewASyear = [ProjStrat.NewASyear{:}];
        else
            error("ProjStrat.NewASyear has an invalid value")
        end
    end
    if ischar(ProjStrat.NewASstrat)
        ProjStrat.NewASstrat = split(ProjStrat.NewASstrat,"_")';
    end
    if ischar(ProjStrat.NewASnum)
        ProjStrat.NewASnum = split(ProjStrat.NewASnum,"_")';
    end
    if isempty(ProjStrat.NewASstrat)
        ProjStrat.NewASstrat = {};
    end
    if isempty(ProjStrat.NewASnum)
        ProjStrat.NewASnum = {};
    end
    if any(size(ProjStrat.NewASyear) ~= size(ProjStrat.NewASstrat)) || any(size(ProjStrat.NewASyear) ~= size(ProjStrat.NewASnum))
        error("ProjStrat.NewASyear, ProjStrat.NewASstrat and ProjStrat.NewASnum should be the same size");
    end
    if ~(isa(ProjStrat.LabTest,"char") || isa(ProjStrat.LabTest,"string"))
        warning("Invalid LabTest value. Setting LabTest = 'Y'")
        ProjStrat.LabTest = 'Y';
    end
    if ~isfield(ProjStrat,"DeploymentTimes")
        ProjStrat.DeploymentTimes = [];
        ProjStrat.DeploymentCoverages = [];
        ProjStrat.TotalTargetDies = [];
    end
end