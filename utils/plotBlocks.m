function plotBlocks(Ae, Be, Lse)
    % plotBlocks Function to plot Hankel decomposition of multiple blocks
    %
    % Inputs:
    %   - Ae: Matrix containing data for matrix multiplication (left)
    %   - Be: Matrix containing data for matrix multiplication (right)
    %   - Lse: Vector containing the rank of each block (number of singular values retained)
    %
    % This function performs the following steps:
    %   1. Iterates over the blocks of matrices defined by Lse.
    %   2. For each block, it computes the product of the corresponding submatrices of Ae and Be.
    %   3. It then applies Hankel matrix decomposition using a helper function `lshankel`.
    %   4. The result of the Hankel decomposition is plotted in a subplot grid.
    %   5. The subplot title contains information about the block rank and decomposition error.
    %
    
    % Create a figure to hold the subplots
    figure;
    
    % Plot a placeholder in the top subplot
    subplot(111); % Placeholder subplot
    plot(1,1);
    
    % Loop through each block defined by the length of Lse
    for r = 1:length(Lse)
        
        % Define index range for current block in Ae and Be
        startIdx = sum(Lse(1:r-1)) + 1;  % Starting index for current block
        endIdx = sum(Lse(1:r));          % Ending index for current block
        
        % Compute the product of the corresponding submatrices of Ae and Be
        Hr = Ae(:, startIdx:endIdx) * Be(:, startIdx:endIdx).'; % Hankel matrix product
        
        % Create a subplot in a grid of size 4xN (4 rows, enough columns for all blocks)
        subplot(4, ceil(length(Lse)/4), r); % Arrange subplots in grid
    
        % Apply Hankel decomposition using the helper function `lshankel`
        [hr, Hrp] = lshankel(Hr);  % hr: decomposed vector, Hrp: Hankel reconstructed
        
        % Plot the decomposed Hankel vector
        plot(hr);
        grid on;
        
        % Add a title with block number, rank, and decomposition error
        title(['Block ' num2str(r) ', rank = ' num2str(Lse(r)) ...
            ', errhankel = ' num2str(norm(Hr - Hrp, 'fro') / norm(Hr(:)), '%2.0e')]);
    end
    end    