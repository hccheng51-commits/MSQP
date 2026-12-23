function [x,u,count,count_index] = MSQP(H,A,b,c,n,m,r,k,L)

% we consider the quadratic programming
% min (1/2)*x'*H*x + c'*x
% subject to A*x <= b
% We require H be diagonal matrix and eigenvalue descent !!!
% n : size of primal variable x
% m : number of constraints (size of dual variable u)
% r : rank of H
% k : initial of parameter of Tiknov regularizer
% L : If the norm of optimal point of regularizer problem x_k
% greater than L, then we stop the algorithm

%% Check input
% if size(A,1) ~= m || size(A,2)~= n || size(H,1)~= n || size(H,2)~=n...
%         || sum(H>0) ~= r || k<=0 || L<=0
%     disp('Input dose not satisfies this algorithm')
% end

%%
nr = n-r;
% H = [D,0;0,0]
D = diag(H);
D = D(1:r);
% A = [B|N]
B = A(:,1:r);
N = A(:,r+1:n);
% c = [c1;c2]
c1 = c(1:r);
c2 = c(r+1:n);

% tolerence
tol = 10^(-8);
% beta
beta = 4;

Z = zeros(m,1);
% compute B*(D\B) and B*(D\c1)+b
BD = B./D';
BB = BD*B';
Bc1 = BD*c1+b;


I = []';         % set initial index set be empty set
u = zeros(m,1);  % initial dual variable u = 0

% solve regularization problem 
% min (1/2)*x'*(H+(1/k)*I)x + c'*x 
% subject to A*x <= b
[x,u0,I,Nosol,~] = DAQP(H,c,A,b,k,I,u);

if Nosol == 1  % [DAQP] detect infeasible
    fprintf('no solution')
end


count_index = 1;  % count the times of change of index set
count = 1;        % count the times of [DAQP] be called

nom_c2 = norm(c2);
while Nosol == 0 
    l = length(I);
    e_feas = 1;       % e_feas = r = min(A*x-b)
    e_dual = 1;       % e_dual = min(u)

    if l == 0  % |I| = 0 i.e., u_* = 0
        u = u0;
        x = [-D.\c1;zeros(nr,1)];
        e_feas = max(A*x-b);
        e_dual = 0;
    else
        % QR decompostion of N_I (use PQR)
        [Q,R,p] = qr(N(I,:)',0);
        % 1. compute r
        r = sum(sum(abs(R),2) > tol);
        % 2. delet row of Q and R corresponding to 0
        Q=Q(:,1:r);   
        R = R(1:r, :);   
        v = Q'*c2;
        % check |Q*c2| = |c2| (tolerence)
        if abs(norm(v) - nom_c2) < tol
            % construct linear system (4.16)
            RPt = zeros(r,l);
            RPt(:,p) = R; 
            M = [zeros(r,r), RPt; RPt', -BB(I,I)];
            y = M\[-v;Bc1(I)];

            % check whether feasible
            u = Z;
            u(I) = y(r+1:end);
            if sum(u(I) < -tol) == 0  % u_I >=0  (tolerence)
                x = [-D.\(B(I,:)'*u(I)+c1); Q*y(1:r)];
                e_feas = max(A*x-b);
                e_dual = min(u);
            end % else u_I < 0 (tolerence)
        end %else |Q*c2| ~= |c2| (tolerence)
    end

    if  e_feas<tol  &&  e_dual> -tol  % (line 11) KKT condition hold
        % check x is minimal solution
        II = find(u(I) > 0);  % find positve index
        ll = length(II);      % length of index
        if ll == l
            % get solution
            break;
        else
            % Check minimal norm
            % check [N_II', N_(II\I)'] [v; \mu] = -w has positve sol. \mu
            % We use QR decomposition project the col. space to (N_II')^\per
            if ll == 0
                Q = 0;
            else
                [Q,~] = qr(RPt(:,II),0);
            end
            J = find(u(I)<=0);
            RR = RPt(:,J);
            RR = RR -  (Q*Q'*RR);
            RR(:,abs(sum(RR,1))<tol) = [];  % delete column which value are zero
            bb = y(1:r);
            bb = bb - Q*(Q'*bb);
            [~,resnom, ~] = lsqnonneg(RR, -bb);
            if resnom < tol % check norm of residual
                % get solution
                break;
            end
        end
    end 
    % KKT does not hold or x is not minimal solution
    Ik = I;
    % update k until index set I change
    while isequal(Ik,I)
        % update k <- beta*k
        k = beta*k;
        % count
        count = count+1;
        % input new k
        % previous index set I and u in [DAQP]
        [x,u0,I,Nosol,~] = DAQP(H,c,A,b,k,Ik,u0);
         % k_check = k
         % norm_check = norm(x)
        if norm(x) > L  % if |x_min| > |x_k| > L
            fprintf('No optimal less than %d',L);
            Nosol = 1;
            break;  % we stop the algorithm
        end
    end
    count_index = count_index+1;
end
    
end