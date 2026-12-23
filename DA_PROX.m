function [x,u0,count] = DA_PROX(H,A,b,c,n,m,r)

tol = 10^(-6);
I = []';
u0 = zeros(m,1);
k = 10^4;


% get initial 
[x0,u0,I,Nosol,~] = DAQP(H,c,A,b,k,I,u0);
if Nosol == 1
    fprintf('no solution')
end


count = 1;
while Nosol == 0 && count < 500
    count = count+1;
    [x,u0,I,Nosol,~] = DAQP(H,c-(1/k)*x0,A,b,k,I,u0);
    if norm(x-x0)/norm(x0) < tol
        break;
    end
    x0 = x;
    
end
end