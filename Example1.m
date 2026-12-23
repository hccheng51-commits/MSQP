clear all;  close all;
%% Construct problem
%rng(105)
n = 3;  m = 2;
r = 2; % rank
H = [10^2;10^(-5);0];
H = diag(H);
c1 = [-10^5;-10^(-2)];
c2 = [0];
c = [c1;c2];
B = [1,1; 0,1];
N = [0; -1];
A = [B,N]; 
b = [1000;0];

f = @(x) (1/2)*x'*H*x + c'*x;
tmp = 1+10^(-7);
x_exact = [10^3/tmp;10^(-4)/tmp;10^(-4)/tmp];

k = 1;
tic
[x,u,ct,ci] = MSQP(H,A,b,c,n,m,r,k,10^8);
toc

%% OSQP
% Create an OSQP object
prob = osqp;

% Setup workspace
l = -10^(10)*ones(m,1);
prob.setup(H, c, A, l, b);

% Solve problem
res = prob.solve();

%% Proximal point iteration
tic
[x2,u2,ct2] = DA_PROX(H,A,b,c,n,m,r);
toc