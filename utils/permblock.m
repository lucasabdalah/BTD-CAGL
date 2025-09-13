function [ps, errs] = permblock(Xb0,Xb,ps)
%PERMBLOCK finds the optimal permutation among two sequences of blocks in
%the mean-square sense. It is used to circumvent the permutation ambiguity
%that arises in practice, allowing correctly evaluating the results.
%
% --- DeCoDa project / GIPSA-Lab ---
%
% v1 - 07/04/2017 J. H. De Morais Goulart
% v2 - 25/08/2017 J. H. De Morais Goulart
%    > Block cells are allowed to have different lengths

B0 = length(Xb0);
B = length(Xb);

if B >= B0

    allperms = perms([1:B0 zeros(1,B-B0)]);

    errs = zeros(size(allperms,1), B0);

    for np = 1:size(allperms,1)
        ii = find(allperms(np,:));
        [~,is] = sort(allperms(np,ii));
        ii = ii(is);
        for b=1:B0
            errs(np,b) = NMSE(Xb0{b},Xb{ii(b)}); % This term was squared without necessity, so erased
        end
    end

    merrs = mean(errs,2);
    [~,p] = min(merrs);
    ii = find(allperms(p,:));
    [~,is] = sort(allperms(p,ii));
    ps = ii(is);
    errs = errs(p,:);
end
