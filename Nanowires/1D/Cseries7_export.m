function Cseries7_export(fig,basename,dpi)
% Export the figure as a vector PDF, a raster PNG and an editable MATLAB FIG.
if nargin < 3 || isempty(dpi), dpi=400; end
outdir=fileparts(basename);
if ~isempty(outdir) && ~exist(outdir,'dir'), mkdir(outdir); end
set(fig,'Color','w','InvertHardcopy','off');
exportgraphics(fig,[basename '.pdf'],'ContentType','vector');
exportgraphics(fig,[basename '.png'],'Resolution',dpi);
savefig(fig,[basename '.fig']);
end
