function [x,u0,I,NoSol,count] = DAQP(H,c,A,b,k,I,u0)

%x = 0;
m = size(A,1);
I0 = (1:m)';

Z = zeros(m,1);

D = diag(H);
D = D+(1/k);
DD = 1./D;
d = A*(DD.*c)+b;
M = A*(DD.*A');
D = sqrt(DD);
MM = A.*D';
%[~,R] = qr(MM');
%MM = R';

tol = 10^(-8);

NoSol = 0;
count = 0;
%% LDL' factorization
MMk = MM(I,:);
[L,D,P] = ldl(M(I,I)); 
D = diag(D);
MMk = P'*MMk;
if size(P,1) ~= 0
    I = P*I;
end


add = 0;  delete = 0;
while  count < 3000
         s = length(I);
         %% Case |I| = 0
        if s == 0
            u0 = Z;
            v = d;
            [v,j] = min(v);
            if min(v) > -tol
                % get solution
                x = -(c./(diag(H)+1/k));
                break;
            else
                I = j;
                L = 1;
                MMk = MM(j,:);
                D = MMk*MMk';
                s = 1;
            end
        end
        %% check M be invertible
        if all(D>tol) % M is nonsingular
            %% Solve uI (LDL' uI = -d(I))
            y = -L\d(I);
            y = y./D;
            uI = L'\y;
            %% Check uI > 0
            if  min(uI) > 0  % uI > 0  % can considr tolerence 
                %% Check primal feasible
                u0 = Z;
                u0(I) = uI;
                if s == m
                    % get solution
                    x = -DD.*(A(I,:)'*uI + c);
                    break;
                else
                    Ic = I0;
                    Ic(I) = [];
                    [v,j] = min(M(Ic,I)*uI+d(Ic));
                    if v > -tol
                        % get solution
                        x = -DD.*(A(I,:)'*uI + c);
                        break;
                    else % we need to add index
                         add = 1;
                    end
                end
            else % uI has nonpositive component, we need delete index
                % If we consider tolerence
                %uI(uI<=tol & uI>0) = -uI(uI<=tol & uI>0);  % other wise p may be positive!!!!!!!!
                if s > 0
                    p = uI-u0(I);
                    delete = 1;
                end
            end
        else % M is singular
            % null vector of M
            i = find(D<tol,1,'last') - 1; % last index
            p = [-(L(1:i,1:i)'\L(i+1,1:i)');1;zeros(s-i-1,1)];
            % g(u) = -(1/2)*u'*M*u - u'd
            if p'*d(I) > 0
                p = -p;
            end
            if all(p>=0)
                fprintf('no solution (g unbounded)');
                NoSol = 1;
                break;
            end
            delete = 1;
        end 
        
        %% Delete index and update matrix L,D and MMk
        if delete == 1
            % find deleted index
            [u,I,i] = FixComponent(u0(I),p,I);
            uI = u0(I);
            if i == s % delete last component 
                L(i,:) = [];
                L(:,i) = [];
                D(i) = [];
                MMk(i,:) = [];
                I(i) = [];
                u0 = Z;
                u0(I) = u;
            else
                % update L and D
                i1 = i+1;
                L2 = L(i1:end,i1:end);
                l = L(i1:end,i);
                [L2,D2,P] = ldl(L2*(D(i1:end).*L2')+D(i)*l*l');
                % permutation!!! use P'
                MMk(i1:end,:) = P'*MMk(i1:end,:);
                L(i1:end,1:i) = P'*L(i1:end,1:i);
                I(i1:end) = P'*I(i1:end);
                uI(i1:end) = P'*uI(i1:end);
                % delete corresponding column and row
                D2 = diag(D2);
                L(i,:) = [];
                L(:,i) = [];
                L(i:end,i:end) = L2;
                D(i) = [];
                D(i:end) = D2;
                % update MMk 
                MMk(i,:) = [];
                %update I and u0
                I(i) = [];
                u0 = Z;
                u0(I) = u;     
            end
            delete = 0;
        end
        %% Add index
        if add == 1
            j = Ic(j);     %!!! index j is for Ic
            I = [I;j];     % add at last component
            % update L and D
            MMj = MM(j,:);
            M2 = MMk*MMj';
            l = L\M2;
            l = l./D;
            del = MMj*MMj' - l'*(D.*l);
            L(s+1,s+1) = 1;
            L(s+1,1:s) = l';
            D = [D;del];
            % update MMk
            MMk = [MMk;MMj];
            add = 0;
        end
        
        count = count+1;  
end
    x = -DD.*(A'*u0 + c);
end