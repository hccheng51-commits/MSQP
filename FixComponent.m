function [u,I,i] = FixComponent(u,p,I)
% u along direction p until touch 0 and delete this index
% I is index
    w = find(p<0);
    [val, idx] = max(u(w)./p(w));
    u = u - val*p;
    i = w(idx);
    u(i) = [];
end