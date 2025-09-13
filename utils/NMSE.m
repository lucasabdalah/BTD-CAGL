%% Normalized Mean Square Error of a Tensor

% INPUTS:
% Y_est:        Estimated data signal
% Y_kno:        Known data signal

% OUTPUTS:
% Y_nmse:       NMSE between the estimated and the known data signal
%% 
function Y_nmse = NMSE(Y_est, Y_kno)
    Y_nmse = frob(Y_est - Y_kno)^2/(frob(Y_kno)^2);
end

