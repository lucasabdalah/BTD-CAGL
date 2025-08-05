function [Xn,ns] = normcol(Xn)

ns = sqrt(sum(abs(Xn).^2));

i0 = (ns == 0);

ns(i0) = 1;

Xn = Xn ./ repmat( ns, [size(Xn,1) 1] );

ns(i0) = 0;
