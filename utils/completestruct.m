function s1 = completestruct(s1,s2)
% COMPLETESRUCT Merges two structures by adding missing fields from s2 to s1
%
%   s1 = completestruct(s1, s2)
% 
% This function takes two input structures, s1 and s2. It compares the fields
% in both structures and adds any fields from s2 that are not already present
% in s1. The result is that s1 will contain all fields from s1 and any missing
% fields from s2.
%
% INPUTS:
%   - s1: First structure to be completed
%   - s2: Second structure with fields that might be missing from s1
%
% OUTPUT:
%   - s1: The completed structure containing all fields from s1 and missing
%        fields from s2.
%
% EXAMPLE:
%   s1 = struct('a', 1, 'b', 2);
%   s2 = struct('b', 3, 'c', 4);
%   s1 = completestruct(s1, s2);
%   % s1 will now be: struct('a', 1, 'b', 2, 'c', 4)
% 
% Please, report any bugs, comments or suggestions to: lucas.abdalah@gtel.ufc.br,
% zarzoso@i3s.univ-cotedazur.fr
% 
% HISTORY: 
%
%    <Please add modification date here>: - <please add modification details here>
%               
% -- 2024/09/DD: Version 1 release: CAPES-COFECUB Project ---------------------
% 
% 2024/09/19: adapted by Lucas Abdalah (I3S lab, UCA, Sophia Antipolis, France)
% - Format the description;
%

% Get the field names of the second structure s2
fields = fieldnames(s2);

% Loop through each field in s2
for f=1:length(fields)
    % Get the current field name
    name = fields{f};  
    
    % If the field is not already in s1, add it from s2
    if ~isfield(s1,name)
        s1.(name) = s2.(name);
    end
end    