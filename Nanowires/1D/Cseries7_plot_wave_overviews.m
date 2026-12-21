function figs=Cseries7_plot_wave_overviews(results,wave_ylim,cfg)
% Plot seven coefficients in three layouts.
%  2x4 wavefunction-only, 2x4 M(x)-only, 7x2 aligned wave/M pairs.
assert(numel(results)==7,'Seven C scans expected.');
allM=[];
for j=1:7, allM=[allM,results{j}.M_local];end %#ok<AGROW>
lo=min(allM); hi=max(allM);
pad=0.055*max(hi-lo,0.1);
common_mass_ylim=[min(0,lo-pad),max(0,hi+pad)];

% A. Component densities on a common vertical scale.
figW=figure('Color','w','NumberTitle','off','Name','Seven wavefunction comparison', ...
    'Units','pixels','Position',[50 50 2320 1130]);
tW=tiledlayout(figW,2,4,'TileSpacing','compact','Padding','compact');
for j=1:7
    r=results{j}; ax=nexttile(tW,j);
    Cseries7_draw_wave(ax,r,wave_ylim,'overview');
    title(ax,Cseries7_label(r.Ceps_meV,cfg.t0_meV), ...
        'Interpreter','latex','FontSize',22,'FontWeight','normal');
    if j>=5,xlabel(ax,'$x/L$','Interpreter','latex','FontSize',20);end
    if j==1 || j==5
        ylabel(ax,'$|\chi_{A,B}(x)|^2$','Interpreter','latex','FontSize',20);
    end
end
ax=nexttile(tW,8);axis(ax,[0 1 0 1]);axis(ax,'off');hold(ax,'on');
line(ax,[.10 .32],[.76 .76],'LineWidth',3,'Color',[.82 .16 .18]);
text(ax,.39,.76,'$\chi_A$','Interpreter','latex','FontSize',24,'VerticalAlignment','middle');
line(ax,[.10 .32],[.60 .60],'LineWidth',3,'Color',[.12 .35 .85]);
text(ax,.39,.60,'$\chi_B$','Interpreter','latex','FontSize',24,'VerticalAlignment','middle');
text(ax,.10,.36,['$h/\Delta=' num2str(cfg.h_over_Delta,'%.2f') '$'], ...
    'Interpreter','latex','FontSize',21);
text(ax,.10,.21,sprintf('Max. strain %.1f%%',100*cfg.epsilon0), ...
    'Interpreter','none','FontSize',19);

% B. Spatial profiles of M(x) on a common vertical scale.
figM=figure('Color','w','NumberTitle','off','Name','Local discriminant: seven-coefficient comparison', ...
    'Units','pixels','Position',[65 65 2320 1130]);
tM=tiledlayout(figM,2,4,'TileSpacing','compact','Padding','compact');
for j=1:7
    r=results{j}; ax=nexttile(tM,j);
    Cseries7_draw_mass(ax,r,common_mass_ylim,'overview');
    title(ax,Cseries7_label(r.Ceps_meV,cfg.t0_meV), ...
        'Interpreter','latex','FontSize',22,'FontWeight','normal');
    if j>=5,xlabel(ax,'$x/L$','Interpreter','latex','FontSize',20);end
    if j==1 || j==5
        ylabel(ax,'$M(x)$ (meV$^2$)','Interpreter','latex','FontSize',20);
    end
end
ax=nexttile(tM,8);axis(ax,[0 1 0 1]);axis(ax,'off');hold(ax,'on');
line(ax,[.07 .32],[.76 .76],'LineWidth',2.5,'Color',[.12 .48 .28]);
text(ax,.38,.76,'$M(x)$','Interpreter','latex','FontSize',23,'VerticalAlignment','middle');
line(ax,[.07 .32],[.61 .61],'LineWidth',1.8,'Color',[.15 .15 .15], ...
    'LineStyle','--');
text(ax,.38,.61,'$M=0$','Interpreter','latex','FontSize',22,'VerticalAlignment','middle');
line(ax,[.07 .32],[.46 .46],'LineWidth',1.6,'Color',[.54 .24 .63], ...
    'LineStyle',':');
text(ax,.38,.46,'Zero crossing','FontName','Times New Roman', ...
    'FontSize',18,'VerticalAlignment','middle');
% The dotted lines indicate spatial zero crossings of M(x).

% C. Component densities and M(x) for each coefficient.
figP=figure('Color','w','NumberTitle','off','Name','Seven paired wave / M panels', ...
    'Units','pixels','Position',[80 80 1580 2380]);
tP=tiledlayout(figP,7,2,'TileSpacing','compact','Padding','compact');
for j=1:7
    r=results{j};
    a1=nexttile(tP,2*j-1); Cseries7_draw_wave(a1,r,wave_ylim,'overview');
    a2=nexttile(tP,2*j); Cseries7_draw_mass(a2,r,common_mass_ylim,'overview');
    title(a1,Cseries7_label(r.Ceps_meV,cfg.t0_meV), ...
        'Interpreter','latex','FontSize',16,'FontWeight','normal');
    if j==7
        xlabel(a1,'$x/L$','Interpreter','latex','FontSize',18);
        xlabel(a2,'$x/L$','Interpreter','latex','FontSize',18);
    end
    ylabel(a1,'$|\chi_{A,B}|^2$','Interpreter','latex','FontSize',16);
    ylabel(a2,'$M$ (meV$^2$)','Interpreter','latex','FontSize',16);
end
figs=struct('wave',figW,'mass',figM,'paired',figP);
end
