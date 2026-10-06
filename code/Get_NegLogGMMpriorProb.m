function neg_log_prior_prob = Get_NegLogGMMpriorProb(x, prior)
%Get_NegLogGMMpriorProb : get neg log prior probability for a set
%       of parameters with a GMM prior definition that incorporates
%       a transformation to +/-Inf and centring and scaling.
% Inputs:
%  x - vector (1 x prior.Nvar) of parameter values corresponding to
%      prior.ParameterNames
%  prior - struct created by
% Process:
%  1. transform and scale parameters
%  2. calculate GMM pdf
%  3. calculate and apply log Jacobian
%
% 1. transform and scale parameters
xx = zeros(1,prior.Nvar);
for i = 1:prior.Nvar
    switch prior.transformation{i}
        case 'log'
            xx(i) = log(x(i));
        case 'logit'
            xx(i) = log(x(i)) - log(1-x(i)); %logit(x(i));
        case 'identity'
            xx(i) = x(i);
    end
end
xx = (xx - prior.centres) ./ prior.scaling;

% 2. get neg log GMM pdf
LogProportion = log(prior.CompProp);
LogMVNprob = zeros(1,prior.Ncomp);
log2pi = log(2)+log(pi);
for i = 1:prior.Ncomp
    d = xx-prior.mu(i,:);
    S = prior.Sigma(:,:,i);
    % e*(S\e') is quicker and more accurate alternative to e*inv(S)*e'
    LogMVNprob(i) = -0.5*(log(det(S)) + d*(S\d') + prior.Nvar*log2pi);
end
neg_log_prior_prob_trans = -logsumexp(LogProportion+LogMVNprob,2);

% 3. calculate log Jacobian
log_jacobian = 0;
for i = 1:prior.Nvar
    lb = prior.lbound(i);
    ub = prior.ubound(i);
    xi = x(i);
    switch prior.transformation{i}
        case 'log'
            lji = -log(xi-lb);
        case 'logit'
            lji = log(ub-lb)-log(ub-xi)-log(xi-lb);
        case 'identity'
            lji = 0;
    end
    log_jacobian = log_jacobian + lji - log(prior.scaling(i));
end
% ...and apply log_jacobian
neg_log_prior_prob = neg_log_prior_prob_trans - log_jacobian;
end

