function Yt = Tensorization_Hankel(Y)
% TENSORIZATION_HANKEL - Transforms each row of a matrix into a Hankel tensor.
%
% This function takes a matrix `Y` as input and transforms each row into 
% a Hankel matrix, resulting in a 3D tensor `Yt` where each slice along 
% the third dimension corresponds to a Hankel matrix created from the 
% respective row of the input matrix.
%
% Input:
%   Y - Input matrix where each row will be converted into a Hankel matrix.
%
% Output:
%   Yt - 3D tensor where each slice Yt(:,:,i) is the Hankel matrix 
%        corresponding to the i-th row of matrix Y.

% Get the number of rows in the input matrix Y
I = size(Y, 1);

% Loop through each row of the matrix Y
for i = 1:I
    % Transform the i-th row of Y into a Hankel matrix and store it in the i-th slice of Yt
    Yt(:,:,i) = Hankelize(Y(i,:));
end
end