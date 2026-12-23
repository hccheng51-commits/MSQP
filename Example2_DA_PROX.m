clear all;  close all;
%% Construct problem
rng(100)
n = 2000;  m = 60;
r = 1000; % rank

for t = 1:50
    t
%r = t*1000;
S = randn(n,n);
D =  rand(r,1);
H = [D;zeros(n-r,1)];
H = diag(H);
c1 = randn(r,1);
c2 = zeros(n-r,1);
c2(1,1) = 1;
c = [c1;c2];
B = randn(m,r);
N = randn(m-1,n-r);
N = [N;-1,zeros(1,n-r-1)];
A = [B,N]; 
b = randn(m,1);

 H = S'*H*S;
 H = (H+H')/2;
 c = S'*c;
 A = A*S;

f = @(x) (1/2)*x'*H*x + c'*x;



k = 100;



% Proximal point iteration
tic

[Q1, D1] = eig(H);
ev = diag(D1);
[dD, idx] = sort(ev, 'descend');
dD(dD<10^(-8)) = 0;
H1 = diag(dD);
Q1 = Q1(:, idx);
c1 = Q1'*c;
A1 = A*Q1;

[x2,u2,ct2] = DA_PROX(H1,A1,b,c1,n,m,r);
t2 = toc


f1 = @(x) (1/2)*x'*H1*x + c1'*x;

% Result

pro_ct(t) = ct2;
pro_time(t) = t2;
pro_feas(t) = max([A1*x2-b;0]);;
pro_nom(t) = norm(x2);

end
