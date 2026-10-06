function NegLogGMMprob = Get_NegLogGMMprob(x, GMM)
%Get_NegLogGMMprob calculate -ve log probability from a GMM.
%   Given a Guassian Mixture Model (GMM) object, calculate
%   the negative log probability of the vector x.
%
% Inputs:
%  x   - 1xV vector of values
%  GMM - an object of class gmmdistribution
%
% Properties of use in GMM:
%  GMM.NumComponents       - scalar, C, number of MVN distributions included
%  GMM.NumVariables        - scalar, V, number of variables
%  GMM.ComponentProportion - 1xNumComponents weight/proportion for each
%                            each MVN in GMM
%  GMM.mu                  - CxV matrix, each row contains mean
%                            parameters for that MVN
%  GMM.Sigma               - CxCxV array of V CxC covariance matrices
%  
%
if ~isa(GMM, 'gmdistribution')
    error('Get_NegLogGMMprob: GMM is not an object of class gmdistribution')
end
if ~all(size(x) == [1 GMM.NumVariables])
    error('Get_NegLogGMMprob: dimensions of x do not match GMM object')
end
LogProportion = log(GMM.ComponentProportion);
LogMVNprob = zeros(1,GMM.NumComponents);
log2pi = log(2)+log(pi);
for i = 1:GMM.NumComponents
    d = x-GMM.mu(i,:);
    S = GMM.Sigma(:,:,i);
    % e*(S\e') is quicker and more accurate version of e*inv(S)*e'
    LogMVNprob(i) = -0.5*(log(det(S)) + d*(S\d') + length(x)*log2pi);
end
NegLogGMMprob = -logsumexp(LogProportion+LogMVNprob,2);
end
