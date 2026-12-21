function Cseries7_draw_wave(ax,r,wave_ylim,display_mode)
% Draw the unnormalized component densities mjA (red) and mjB (blue).
if nargin<4, display_mode='overview'; end
red=[0.82 0.16 0.18]; blue=[0.12 0.35 0.85];
hold(ax,'on');
a=area(ax,r.x,r.mjA,'FaceColor',red,'EdgeColor',red,'LineWidth',0.95);
b=area(ax,r.x,r.mjB,'FaceColor',blue,'EdgeColor',blue,'LineWidth',0.95);
a.FaceAlpha=0.33; b.FaceAlpha=0.33;
% Overlay the density curves on the filled areas.
plot(ax,r.x,r.mjA,'Color',red,'LineWidth',1.55);
plot(ax,r.x,r.mjB,'Color',blue,'LineWidth',1.55);
xlim(ax,[0 1]); ylim(ax,wave_ylim); xticks(ax,0:0.2:1);
set(ax,'LineWidth',1.65,'FontName','Times New Roman', ...
    'FontSize',strcmpi(display_mode,'individual')*3+15, ...
    'FontWeight','bold','Box','on','TickDir','in');
if strcmpi(display_mode,'individual')
    ylabel(ax,'$|\chi_{A,B}(x)|^2$','Interpreter','latex','FontSize',23);
    title(ax,Cseries7_label(r.Ceps_meV,r.t0_meV), ...
        'Interpreter','latex','FontWeight','normal','FontSize',21);
    legend(ax,[a,b],{'$\chi_A$','$\chi_B$'},'Interpreter','latex', ...
        'FontSize',15,'Box','off','Location','northeast');
end
end

