function fig = Cseries7_plot_energy_individual(HH,Esplit,xi,MPx_L,Delta,C_meV,cfg)
% Single-coefficient dual-axis plot of finite-size energy scales and polarization.
% The finite-size excitation scale is xi = 2*E2.
x=HH(:).'/Delta;
assert(numel(x)==numel(Esplit) && numel(x)==numel(xi) && ...
    numel(x)==numel(MPx_L),'Energy and MP arrays must have matching sizes.');
fig=figure('Color','w','Name',sprintf('Cseries energy C/t0 = %.2g',C_meV/cfg.t0_meV), ...
    'NumberTitle','off'); % Default MATLAB figure dimensions.
ax=axes('Parent',fig,'Position',[0.14 0.18 0.73 0.75]);
blue=[0 0 1]; red=[1 0 0];
yyaxis(ax,'left'); hold(ax,'on');
ylim(ax,cfg.energy_ylim);
p1=plot(ax,x,Esplit(:).'/Delta,'-','Color',blue,'LineWidth',2);
p2=plot(ax,x,xi(:).'/Delta,'-.','Color',blue,'LineWidth',2);
ylim(ax,cfg.energy_ylim); yticks(ax,cfg.energy_ticks);
ylab1=ylabel(ax,'$E/\Delta$','Interpreter','latex', ...
    'FontSize',30,'FontName','Times New Roman'); ylab1.Color=blue;
yyaxis(ax,'right');
p3=plot(ax,x,MPx_L(:).','-','Color',red,'LineWidth',2);
ylim(ax,cfg.pol_ylim); yticks(ax,cfg.pol_ticks);
ylab2=ylabel(ax,'$\mathcal{P}^{l}$','Interpreter','latex', ...
    'FontSize',30,'FontName','Times New Roman'); ylab2.Color=red;
xlabel(ax,'$h/\Delta$','FontSize',30,'Interpreter','latex','FontName','Times New Roman');
xlim(ax,[x(1),x(end)]);
% Tick-label settings for both vertical axes.
set(ax,'LineWidth',3,'FontSize',29,'FontWeight','bold', ...
    'FontName','Times New Roman','Box','on','TickDir','in');
ax.YAxis(1).Color=blue; ax.YAxis(2).Color=red;
if cfg.individual_show_C_label
    % Short in-panel annotation; no heading above the plot.
    yyaxis(ax,'left');
    text(ax,0.04,0.95,Cseries7_label(C_meV,cfg.t0_meV), ...
        'Units','normalized','Interpreter','latex','FontSize',18, ...
        'FontName','Times New Roman','VerticalAlignment','top', ...
        'BackgroundColor','white','Margin',2);
end
if cfg.individual_show_legend
    legend(ax,[p1 p2 p3],{'$\delta E$','$\xi=2E_2$','$\mathcal{P}^{l}$'}, ...
        'Interpreter','latex','FontName','Times New Roman', ...
        'FontSize',14,'Box','off','Location','northeast');
end
if max([Esplit(:);xi(:)]/Delta)>cfg.energy_ylim(2)+1e-8
    warning('C/t0=%.3g: energies extend above upper y-axis %.2f Delta; plotted values are clipped.', ...
        C_meV/cfg.t0_meV,cfg.energy_ylim(2));
end
if min(MPx_L(:))<cfg.pol_ylim(1)-1e-8 || max(MPx_L(:))>cfg.pol_ylim(2)+1e-8
    warning('C/t0=%.3g: some P_L points lie outside [%g,%g].', ...
        C_meV/cfg.t0_meV,cfg.pol_ylim(1),cfg.pol_ylim(2));
end
end
