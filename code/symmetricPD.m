function Gstar = symmetricPD(G,varargin)
%PDforce : test for negative eigenvalues of G.
%          If any are found, transform G to ensure PD
%
% Input: G a covariance matrix
% Output: G or a PD transformation of G

% Optional argument to prevent warning message
warning_msg = true;
thresh = 0;
if nargin ~= 1
    if any(strcmp(varargin,'nowarning'))
        warning_msg = false;
    % else
    %     error(['Unrecognised option to symmetricPD : ' varargin])
    end
    var_idx = find(strcmp(varargin,'threshold'));
    if ~isempty(var_idx)
        thresh = varargin{var_idx(1)+1};
    end
end
G = (G + G')/2;  % Ensure that G is symmetric
[U,D] = eig(G);  % Create eigenvector decomposition
if any(diag(D)<0) % if G is not positive semi-definite, transform G to PD
    Gstar = LRS14(U,D,thresh);
    if warning_msg
        % Diagnostic outputs
        dfile = ['LRS14-dt',datestr(datetime,'yyyymmdd_HHMMSS'),'-',num2str(random('poisson',100)),'.mat'];
        save(dfile,'U','D','G','Gstar');
        warning(['symmetricPD: LRS14 - Covariance matrix transformed to PD, see ',dfile])
    end
else                   % return G
    Gstar = G;
end

end

function Gstar = LRS14(U,D,thresh)
%LRS14 transform a covariance matrix G to have +ve eigenvalues
%   Using Larry Schaeffer's method to deal with
%   singularities in a covariance matrix.
%   It is a simple, unweighted procedure that
%   does not "move" the matrix too much from it's
%   input value.
%   Negative eigenvalues are replaced by a function
%   of the smallest positive eigenvalue and a new
%   covariance matrix is generated.
%
%   http://animalbiosciences.uoguelph.ca/~lrs/ELARES/PDforce.pdf
%   Steps 1 to 3 are as in PDforce.pdf
%
% Inputs: U eigenvectors of G
%         D diagonal matrix containing eigenvalues of G
% Step 1
d = diag(D);
s = sum(d(d<=thresh))*2;
t = (s*s*100)+1;
% Step 2
p = min(d(d>thresh));     % smallest positive eigenvalue of G
n = d(d<=thresh);         % negative eigenvalues of G
nStar = p.*(s-n).*(s-n)/t;   % "new" eigenvalues for G^* (Gstar)
d(d<=0) = nStar;             % D^*
Dstar = diag(d);
% Step 3
Gstar = U*Dstar*U';

end
