% This script adds 'utils' subdirectory to MATLAB's search path to enable access to helper functions
% This ensures that all functions in the folder are available throughout the project. 
% The path addition is temporary and lasts only for the current MATLAB session. 
% For permanent access, consider using pathtool or savepath in a startup.m file.
% 
% Please, report any bugs, comments or suggestions to: lucas.abdalah@gtel.ufc.br,
% zarzoso@i3s.univ-cotedazur.fr
% 
% HISTORY: 
%               
% 2025/07/25: Created by Lucas Abdalah (I3S lab, UCA, Sophia Antipolis, France)
% 

try 
  addpath('utils');
catch
    warning("Impossible to add utils path")
end 