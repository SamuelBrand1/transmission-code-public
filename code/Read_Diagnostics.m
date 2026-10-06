function [Diag] = Read_Diagnostics(RunInfo)
%Read_Diagnostics
%   Read the Diagnostics* file defined by RunInfo and return
%   a struct containing the key-value pairs (all values are numeric)
%
% open text (t) file in with read permission (r)
[fid, msg] = fopen(RunInfo.FitFilePath('Diagnostics', ''), 'rt');
assert(fid > 0, msg);
while ~feof(fid)
    str = fgetl(fid);                                     % read line
    spl = split(str, ' = ');                              % split line
    Diag.(strrep(spl{1}, ' ', '_')) = str2double(spl{2}); % store key-value pair
end
end
