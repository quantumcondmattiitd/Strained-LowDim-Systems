function label = Cseries7_label(C,t0)
% Exact LaTeX panel labels for the seven signed C/t0 values.
r = C/t0;
reference = [-2 -1 -0.5 0 0.5 1 2];
tags = {'-2','-1','-\frac{1}{2}','0','\frac{1}{2}','1','2'};
[err,idx] = min(abs(r-reference));
if err < 1e-8
    value = tags{idx};
else
    value = num2str(r,'%.3g');
end
label = ['$C_{\varepsilon}/t_0=' value '$'];
end
