function H = projhankel(H)
% PROJHANKEL Projects a given matrix onto a Hankel matrix.
% A Hankel matrix has constant values along its anti-diagonals (from
% top-left to bottom-right). This function takes a matrix H and returns
% the corresponding Hankel matrix by averaging values along the 
% anti-diagonals.

% Initialize a vector to store the mean of each anti-diagonal.
h = zeros(sum(size(H))-1, 1);

% Flip the matrix horizontally (reverse the columns).
H = fliplr(H);

% Loop through each anti-diagonal of the flipped matrix.
for i = 1:length(h)
    % Calculate the mean of the current anti-diagonal and store it in h.
    h(i) = mean(diag( H, i - size(H,1) ));
end

% Flip the vector h upside down to match the Hankel structure.
h = flipud(h);

% Reconstruct the Hankel matrix using the vector h.
% The first part of h defines the first column, and the remaining
% part defines the last row of the Hankel matrix.
H = hankel(h(1:size(H,1)),h(size(H,1):end));

end