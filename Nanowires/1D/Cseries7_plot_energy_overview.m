function fig = Cseries7_plot_energy_overview(results,cfg)
% Plot seven field sweeps with a shared legend in the eighth tile.
% The input arrays are supplied by the coefficient scan.
nC=numel(results); assert(nC==7,'Expected seven coefficients.');
xref=results(1).HH(:).'/results(1).delta;
for j=2:nC
    xj=results(j).HH(:).'/results(j).delta;
    assert(numel(xj)==numel(xref) && max(abs(xj-xref))<1e-9, ...
        'Comparison requires identical h/Delta grids for every C.');
end
fig=figure('Color','w','Name','C-series seven-panel energy/MP comparison', ...
    'NumberTitle','off','Units','pixels','Position',[40 40 2400 1140]);
t=tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');
blue=[0 0 1]; red=[1 0 0];
for ic=1:nC
    r=results(ic); ax=nexttile(t,ic); x=r.HH(:).'/r.delta;
    yyaxis(ax,'left'); hold(ax,'on'); ylim(ax,cfg.energy_ylim);
    plot(ax,x,r.Esplit(:).'/r.delta,'-','Color',blue,'LineWidth',2.1);
    plot(ax,x,r.xi(:).'/r.delta,'-.','Color',blue,'LineWidth',2.1);
    ylim(ax,cfg.energy_ylim); yticks(ax,cfg.energy_ticks);
    yyaxis(ax,'right');
    plot(ax,x,r.MPx_L(:).','-','Color',red,'LineWidth',2.1);
    ylim(ax,cfg.pol_ylim); yticks(ax,cfg.pol_ticks);
    xlim(ax,[xref(1) xref(end)]);
    set(ax,'FontName','Times New Roman','FontSize',19,'FontWeight','bold', ...
        'LineWidth',1.8,'Box','on','TickDir','in');
    ax.YAxis(1).Color=blue; ax.YAxis(2).Color=red;
    title(ax,Cseries7_label(r.Ceps1_meV,cfg.t0_meV), ...
        'Interpreter','latex','FontWeight','normal','FontSize',21);
    if ic>=5
        xlabel(ax,'$h/\Delta$','Interpreter','latex','FontSize',19);
    end
    if ic==1 || ic==5
        yyaxis(ax,'left');
        yl=ylabel(ax,'$E/\Delta$','Interpreter','latex','FontSize',20);yl.Color=blue;
    end
    if ic==4 || ic==7
        yyaxis(ax,'right');
        yl=ylabel(ax,'$\mathcal{P}^{l}$','Interpreter','latex','FontSize',19);yl.Color=red;
    end
end
ax=nexttile(t,8); hold(ax,'on');
axis(ax,[0 1 0 1]); axis(ax,'off');
text(ax,0.05,0.92,'Legend','Units','normalized','FontSize',23, ...
    'FontName','Times New Roman','FontWeight','bold');
line(ax,[0.07 0.36],[0.74 0.74],'Color',blue,'LineWidth',2.8);
text(ax,0.41,0.74,'$\delta E/\Delta$','Interpreter','latex','FontSize',20, ...
    'VerticalAlignment','middle');
line(ax,[0.07 0.36],[0.58 0.58],'Color',blue,'LineStyle','-.','LineWidth',2.8);
text(ax,0.41,0.58,'$\xi/\Delta$','Interpreter','latex','FontSize',20, ...
    'VerticalAlignment','middle');
line(ax,[0.07 0.36],[0.42 0.42],'Color',red,'LineWidth',2.8);
text(ax,0.41,0.42,'$\mathcal{P}^{l}$','Interpreter','latex','FontSize',20, ...
    'VerticalAlignment','middle');
text(ax,0.05,0.22,sprintf('Max. strain: %.1f%%',100*cfg.epsilon0), ...
    'FontSize',17,'FontName','Times New Roman');
% All panels use the computed arrays and common axis limits.
end
