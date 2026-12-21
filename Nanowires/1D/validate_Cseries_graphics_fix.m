function validate_Cseries_graphics_fix()
% VALIDATE_CSERIES_GRAPHICS_FIX
% Perform a lightweight graphics check before a long coefficient scan.
% The test does not construct or diagonalize a Hamiltonian.
f = figure('Visible','off','Color','w');
try
    ax = axes('Parent',f);
    x = linspace(0,4,11);
    yyaxis(ax,'left');
    hold(ax,'on');
    p1 = plot(ax,x,0.1+0.2*sin(x),'b-');
    p2 = plot(ax,x,0.8+0.1*cos(x),'b-.');
    yyaxis(ax,'right');
    p3 = plot(ax,x,0.3*sin(x),'r-');
    ht = title(ax,'$C_{\varepsilon}/t_0$','Interpreter','latex');
    assert(isgraphics(ht),'The coefficient label could not be drawn.');
    legend(ax,[p1,p2,p3],{'Splitting','Separation','Polarization'}, ...
        'Location','best');
    drawnow;
    close(f);
    fprintf('C-series graphics check passed.\n');
catch ME
    if isgraphics(f), close(f); end
    rethrow(ME);
end
end
