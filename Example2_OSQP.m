clear all;  close all;
%% Construct problem
rng(150)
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



%k = 100;


% OSQP
%Create an OSQP object
tic
prob = osqp;
% Close output of information
settings = prob.default_settings();
settings.verbose = false; 
% Setup workspace
l = -10^(10)*ones(m,1);
prob.setup(H, c, A, l, b, settings);

% Solve problem
res = prob.solve();
tt = toc

% Result
os_ct(t) = res.info.iter;

os_time(t) = res.info.run_time;

os_feas(t) = max([A*res.x-b;0]);;
os_nom(t) = norm(res.x);
end
