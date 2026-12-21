function Cseries7_draw_mass(ax,r,mass_ylim,display_mode)
if nargin<4, display_mode='overview'; end
green=[0.12 0.48 0.28]; violet=[0.54 0.24 0.63];
hold(ax,'on');
plot(ax,r.x,r.M_local,'Color',green,'LineWidth',2.25);
yline(ax,0,'--','Color',[0.15 0.15 0.15],'LineWidth',1.15);
for k=1:numel(r.mass_zero_crossings_x)
    xline(ax,r.mass_zero_crossings_x(k),':','Color',violet,'LineWidth',1.1);
end
xlim(ax,[0 1]); xticks(ax,0:0.2:1);
if ~isempty(mass_ylim),ylim(ax,mass_ylim);end
set(ax,'LineWidth',1.65,'FontName','Times New Roman', ...
    'FontSize',strcmpi(display_mode,'individual')*3+15, ...
    'FontWeight','bold','Box','on','TickDir','in');
if strcmpi(display_mode,'individual')
    xlabel(ax,'$x/L$','Interpreter','latex','FontSize',23);
    ylabel(ax,'$M(x)$ (meV$^2$)','Interpreter','latex','FontSize',21);
    title(ax,'Local $k=0$ discriminant', ...
        'Interpreter','latex','FontWeight','normal','FontSize',17);
end
end
