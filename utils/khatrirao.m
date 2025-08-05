function KR = khatrirao(A,B);
    
    KR = [kron(A(:,1),B(:,1))];
    for i = 2:size(A,2)
        KR = [KR kron(A(:,i),B(:,i))];
    end

end