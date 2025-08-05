function [l, Ll] = lslowner(L, delta)

I = size(L,2);
J = I;
P = I;

%Computing U and alphas
for p = 1:P
    for j = 1:J
        U(p,j) = 1/(delta*(2*(p-j) - 1))^2;
    end
    
    alpha(p) = sum(U(p,:));    
end

%Computing V and betas
for p = 1:P
    for i = 1:I
        V(p,i) = 1/(delta*(2*(i-p) - 1))^2;
    end
    
    beta(p) = -sum(V(p,:));    
end

%Computing Z
for p = 1:P
    aux = 0;
    for j = 1:J
        aux = aux + L(p,j)/(delta*(2*(p-j) - 1));    
    end
    z(p) = aux/alpha(p);
end

%Computing W
for p = 1:P
    aux = 0;
    for i = 1:I
        aux = aux + L(i,p)/(delta*(2*(i-p) - 1));    
    end
    w(p) = aux/beta(p);
end

%Building the matrices
ZW = [z.'; w.'];
D = [eye(P) -diag(1./alpha)*U; diag(1./beta)*V eye(P)];

%Setting a(0) = 0
D = D(2:end,2:end);
ZW = ZW(2:end);

%Finding a and b
AB = D\ZW;
AB = [0;AB];

a = AB(1:P);
b = AB(P+1:end);

%Reconstructed signal
l = [];
for p = 1:P
    l = [l a(p) b(p)];
end

%Löwner matrices
if nargout == 2
    for i = 1:I
        for j = 1:J
            Ll(i,j) = (a(i) - b(j))/(delta*(2*(i-j) - 1));
        end
    end
end
