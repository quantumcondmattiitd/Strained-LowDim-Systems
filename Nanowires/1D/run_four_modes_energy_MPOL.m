function run_four_modes_energy_MPOL()
% RUN_FOUR_MODES_ENERGY_MPOL
% Optional comparison of three strain responses and a fixed-diagonal
% reference. To calculate the three strained rows in Fig. 18 separately,
% use Energy_spectrum_MPOL_plot.m with the settings in the README.
%
% OUTPUTS
%   * Four individual energy and polarization figures
%   * One 2-by-2 comparison using the same arrays
%   * MAT file with numerical results (plus PNG/PDF/FIG figures)
%
% PLOTTING CONVENTIONS:
%   deltaE/Delta       solid BLUE        [left y axis]
%   xi/Delta = 2E2/D  dash-dot BLUE      [left y axis]
%   P_L               solid RED         [right y axis]
%   left axis BLUE; right axis RED; Times New Roman, bold 29 pt ticks,
%   30 pt LaTeX labels, 3 pt axes, 2 pt curves.
%   Left E/Delta axis 0:0.5:2.5; right P_L axis -1:0.5:0.
% Individual plots use the default MATLAB window size.
%
% All four runs use identical mu, h sweep, strain, profile, disorder.
% The spectrum and polarization definitions follow Energy_spectrum_MPOL_plot.m.
% Requirements: MATLAB R2023b and supporting .m files in this folder.
%
% Each field and mode requires a full diagonalization of a 4N-by-4N matrix.
% The default sweep performs 424 diagonalizations.

clc;
[as,t0,alpha0,Delta,N] = paramset(0);

%% ====================== USER SETTINGS ================================
cfg.epsilon0 = 0.016;                  % maximum strain: 0.01/0.02/0.03 = 1/2/3%
cfg.mu_meV = 3.3333*Delta;          % same chemical potential in all modes
cfg.profile_flag = 'both';         % 'both' (symmetric), 'one' (linear)
cfg.gamma_t = 1.0;
cfg.gamma_alpha = 1.0;

% Explicit phenomenological scalar coefficient in meV.
% 2*t0 is the phenomenological reference coefficient used in the manuscript.
cfg.Ceps1_meV = 2*t0;
cfg.Ceps2_meV = 0;

% The four entries determine the layout of the comparison figure.
cfg.study_modes = {'combined', 'band_shift_only', ...
                   'kinetic_soc_only', 'fixed_onsite_artifact'};

cfg.hvals = 106;                     % Number of field samples per response.
cfg.hc_limits = [0.05,4.01];        % h = hc * linspace(0.05,4.01,hvals)

% Same disorder realization is reused for all four calculations.
cfg.disorder_flag = 'clean';        % 'clean', 'stored', or 'generated'
cfg.stored_configuration = 4;
cfg.V0_meV = 2.0;
cfg.lambda_dis_nm = 10;
cfg.nd_per_um = 20;
cfg.seed = 1;

% Plotting conventions.
cfg.line_width = 2;
cfg.axis_line_width = 3;
cfg.fs_ticks = 29;  % Left/right y-axis tick numbers; also x-axis ticks
cfg.fs_labels = 30;
cfg.fs_legend = 17;
cfg.font_name = 'Times New Roman';
cfg.mp_ylim = [-1, 0];           % red right axis limits
cfg.mp_yticks = [-1, -0.5, 0];  % red right axis tick positions
cfg.energy_ylim = [0, 2.5];      % blue left axis limits; clips values above 2.5
cfg.energy_yticks = 0:0.5:2.5; % blue left axis tick positions
cfg.show_individual_title = false; % no heading above the individual plots
cfg.overview_title = true;        % preserve comparison figure heading

cfg.save_figures = true;
cfg.save_data = true;
cfg.close_figures_after_save = false;
cfg.output_dir = 'Four_mode_energy_MPOL_blue_red';
%% ======================================================================

assert(mod(N,2)==0 && N>=4,'Expected even N>=4 for original half-wire MP.');
assert(isscalar(cfg.epsilon0) && isfinite(cfg.epsilon0) && cfg.epsilon0>=0, ...
    'epsilon0 must be nonnegative and finite.');
assert(isscalar(cfg.hvals) && cfg.hvals>=2 && cfg.hvals==fix(cfg.hvals), ...
    'cfg.hvals must be an integer >= 2.');
assert(numel(cfg.hc_limits)==2 && cfg.hc_limits(1)>0 && ...
       cfg.hc_limits(2)>cfg.hc_limits(1),'Invalid h range.');
assert(numel(cfg.study_modes)==4,'Expected the 4 controlled study modes.');
assert(numel(unique(cfg.study_modes))==4,'Study modes must be distinct.');
assert(all(isfinite([cfg.Ceps1_meV,cfg.Ceps2_meV])),'C values must be finite.');
assert(numel(cfg.mp_ylim)==2 && diff(cfg.mp_ylim)>0,'Invalid MP y limits.');
assert(all(cfg.mp_yticks >= cfg.mp_ylim(1) & cfg.mp_yticks <= cfg.mp_ylim(2)), ...
    'Right-axis tick positions must lie within the MP limits.');
assert(numel(cfg.energy_ylim)==2 && diff(cfg.energy_ylim)>0, ...
    'Invalid energy-axis limits.');
assert(all(cfg.energy_yticks >= cfg.energy_ylim(1) & ...
           cfg.energy_yticks <= cfg.energy_ylim(2)), ...
    'Left-axis tick positions must lie within the energy limits.');
if strcmpi(cfg.disorder_flag,'stored') && N~=400
    error('Stored disorder files correspond to N=400.');
end

needed = {'build_strain_model_1D','matrix_H_1Dnanowire','VIMP_stored', ...
          'VIMP_generate'};
for k=1:numel(needed)
    assert(exist(needed{k},'file')==2, ...
        'Missing helper %s.m. Run from the extracted package folder.',needed{k});
end
if ~exist(cfg.output_dir,'dir'), mkdir(cfg.output_dir); end

hc = sqrt(cfg.mu_meV^2+Delta^2);
HH = linspace(cfg.hc_limits(1)*hc,cfg.hc_limits(2)*hc,cfg.hvals);
x = HH./Delta;

% Stored chemical-potential variations enter the Hamiltonian as Vdis = -dmu_dis.
switch lower(cfg.disorder_flag)
    case 'clean'
        Vdis = zeros(1,N);
    case 'stored'
        Vdis = -reshape(VIMP_stored(cfg.stored_configuration),1,[]);
    case 'generated'
        Vdis = -reshape(VIMP_generate(N,as,cfg.V0_meV, ...
            cfg.lambda_dis_nm,cfg.nd_per_um,cfg.seed),1,[]);
    otherwise
        error('Unrecognized disorder_flag %s.',cfg.disorder_flag);
end
assert(numel(Vdis)==N,'Disorder potential must have N sites.');

opts = struct('gamma_t',cfg.gamma_t,'beta_t2',0, ...
              'gamma_alpha',cfg.gamma_alpha,'beta_alpha2',0, ...
              'scalar_response','custom','Ceps1_meV',cfg.Ceps1_meV, ...
              'Ceps2_meV',cfg.Ceps2_meV);

nModes=numel(cfg.study_modes);
results=cell(1,nModes);
for im=1:nModes
    mode=cfg.study_modes{im};
    fprintf('\n[%d/%d] %s  |  eps=%.2f%%  |  C=%.4f meV  |  h points=%d\n', ...
        im,nModes,mode,100*cfg.epsilon0,cfg.Ceps1_meV,cfg.hvals);
    strain_model=build_strain_model_1D(N,t0,alpha0,cfg.epsilon0, ...
        cfg.profile_flag,mode,opts);
    results{im}=compute_mode_spectrum(strain_model,mode, ...
        N,t0,alpha0,Delta,cfg.mu_meV,HH,Vdis,cfg);
end

% All panels share the SAME energy-axis limits for fair visual comparison.
if isempty(cfg.energy_ylim)
    maxE=0;
    for im=1:nModes
        r=results{im};
        maxE=max(maxE,max([r.Esplit./Delta,r.xi./Delta]));
    end
    energy_ylim=[0,max(0.5,ceil(1.08*maxE*2)/2)];
else
    energy_ylim=cfg.energy_ylim;
end

for im=1:nModes
    mode=cfg.study_modes{im};
    name=pretty_name(mode);
    % Same on-screen canvas size as an ordinary MATLAB 'figure;' window.
    % The individual panels use the default MATLAB figure dimensions.
    fig=figure('Color','w','Name',['Energy/MP | ' name], ...
        'NumberTitle','off');
    ax=axes('Parent',fig,'Position',[0.12 0.17 0.77 0.74]);
    draw_mode_panel(ax,results{im},x,Delta,energy_ylim,cfg,true);
    if cfg.show_individual_title
        title(ax,sprintf('%s   |   max. strain %.2f%%',name,100*cfg.epsilon0), ...
            'FontName',cfg.font_name,'FontWeight','bold','FontSize',18, ...
            'Interpreter','none');
    end
    if cfg.save_figures
        base=fullfile(cfg.output_dir,sprintf('Energy_MPOL_%s',mode));
        save_three_formats(fig,base);
    end
    if cfg.close_figures_after_save, close(fig); end
end

% Reuse the calculated arrays for the overview.
figOverview=figure('Color','w','Name','Four-mode energy/MP comparison', ...
    'NumberTitle','off','Units','pixels','Position',[45 45 2150 1570]);
tl=tiledlayout(figOverview,2,2,'Padding','loose','TileSpacing','loose');
for im=1:nModes
    ax=nexttile(tl,im);
    draw_mode_panel(ax,results{im},x,Delta,energy_ylim,cfg,im==1);
    title(ax,pretty_name(cfg.study_modes{im}), ...
        'FontName',cfg.font_name,'FontWeight','bold','FontSize',26, ...
        'Interpreter','none');
end
if cfg.overview_title
    title(tl,sprintf('Strain-response comparison  |  max. strain %.2f%%  |  C_{\\epsilon}=%.3f meV', ...
        100*cfg.epsilon0,cfg.Ceps1_meV), ...
        'FontName',cfg.font_name,'FontWeight','bold', ...
        'FontSize',23,'Interpreter','tex');
end
if cfg.save_figures
    base=fullfile(cfg.output_dir,'Four_modes_2x2_comparison');
    save_three_formats(figOverview,base);
end
if cfg.close_figures_after_save, close(figOverview); end

if cfg.save_data
    save(fullfile(cfg.output_dir,'Four_mode_energy_MPOL_results.mat'), ...
        'results','cfg','HH','Delta','hc','t0','alpha0','Vdis','energy_ylim','-v7.3');
end

fprintf('\nFinished. Saved four individual figures and one 2x2 comparison in:\n%s\n', ...
    fullfile(pwd,cfg.output_dir));
fprintf('Note: xi=2*E2 is finite-size BdG pair separation, NOT automatically the bulk gap.\n');
fprintf('Diagnostic: fixed_onsite_artifact uses the normalized strain profile with a fixed onsite term 2*t0.\n');
end

function r=compute_mode_spectrum(sm,mode,N,t0,alpha0,Delta,mu,HH,Vdis,cfg)
% Use ascending eigenvalue order and Gaussian weights at zero energy.
nH=numel(HH);
r=struct();
r.mode=mode;
r.epsilon0=cfg.epsilon0;
r.Ceps1_meV=sm.Ceps1_meV;
r.max_abs_Vstrain_meV=max(abs(sm.Vstrain));
r.HH=HH;
r.E1=zeros(1,nH);
r.E2=zeros(1,nH);
r.Esplit=zeros(1,nH);
r.xi=zeros(1,nH);
r.level_spacing=zeros(1,nH);
r.MPx_L=zeros(1,nH);
r.MPx_R=zeros(1,nH);
r.MP_product=zeros(1,nH);

Vscalar=Vdis+sm.Vstrain;
for ih=1:nH
    h=HH(ih);
    H=matrix_H_1Dnanowire(N,sm.t_bond,sm.alpha_bond, ...
        sm.kinetic_diag,mu,Vscalar,Delta,h);

    % Diagonalize the full Hamiltonian and sort the eigenstates by energy.
    [vec,D]=eig(H,'vector');
    [d,idx_sort]=sort(real(D),'ascend');
    vec=vec(:,idx_sort);
    r.E1(ih)=d(2*N+1);
    r.E2(ih)=d(2*N+2);
    r.xi(ih)=2*r.E2(ih);
    r.level_spacing(ih)=r.E2(ih)-r.E1(ih);
    r.Esplit(ih)=d(2*N+1)-d(2*N);

    % Gaussian-weighted Majorana polarization at zero energy.
    % rows: 1=u_up,2=u_down,3=v_down,4=v_up on each site.
    % vec(p:4:end,:) is [site x BdG eigenstate].
    gauss=exp(-(d./(Delta/25)).^2);
    p_site=2*real( ...
       vec(2:4:end,:).*conj(vec(3:4:end,:)) - ...
       vec(1:4:end,:).*conj(vec(4:4:end,:)) )*gauss(:);
    r.MPx_L(ih)=sum(p_site(1:N/2));
    r.MPx_R(ih)=sum(p_site(N/2+1:end));
    r.MP_product(ih)=conj(r.MPx_L(ih))*r.MPx_R(ih);
    fprintf('    %s: %d/%d\n',mode,ih,nH);
end
end

function draw_mode_panel(ax,r,x,Delta,energy_ylim,cfg,showLegend)
% Dual-axis plotting conventions for the energy scales and polarization.
blue=[0 0 1];
red=[1 0 0];

yyaxis(ax,'left');
p1=plot(ax,x,r.Esplit./Delta,'Color',blue, ...
    'LineStyle','-','LineWidth',cfg.line_width);
hold(ax,'on');
p2=plot(ax,x,r.xi./Delta,'Color',blue, ...
    'LineStyle','-.','LineWidth',cfg.line_width);
ylim(ax,energy_ylim);
yticks(ax,cfg.energy_yticks);
yl=ylabel(ax,'$E/\Delta$','Interpreter','latex','FontSize',cfg.fs_labels, ...
    'FontName',cfg.font_name);
yl.Color=blue;

yyaxis(ax,'right');
p3=plot(ax,x,r.MPx_L,'Color',red, ...
    'LineStyle','-','LineWidth',cfg.line_width);
ylim(ax,cfg.mp_ylim);
yticks(ax,cfg.mp_yticks);
yr=ylabel(ax,'$\mathcal{P}^{l}$','Interpreter','latex','FontSize',cfg.fs_labels, ...
    'FontName',cfg.font_name);
yr.Color=red;

xlabel(ax,'$h/\Delta$','Interpreter','latex','FontSize',cfg.fs_labels, ...
    'FontName',cfg.font_name);
xlim(ax,[min(x),max(x)]);
set(ax,'LineWidth',cfg.axis_line_width,'FontName',cfg.font_name, ...
    'FontSize',cfg.fs_ticks,'FontWeight','bold','Box','on','TickDir','in');
ax.YAxis(1).Color=blue;
ax.YAxis(2).Color=red;


if showLegend
    legend(ax,[p1,p2,p3],{'$\delta E$','$\xi$','$\mathcal{P}^{l}$'}, ...
        'Interpreter','latex','FontName',cfg.font_name, ...
        'FontSize',cfg.fs_legend,'Location','northeast', 'Box','off');
end
if any((r.Esplit./Delta) > cfg.energy_ylim(2)+1e-3 | ...
       (r.xi./Delta) > cfg.energy_ylim(2)+1e-3)
    warning('Mode %s: some energy curves exceed 2.5 and will be clipped.',r.mode);
end
if any(r.MPx_L < cfg.mp_ylim(1)-1e-3 | r.MPx_L > cfg.mp_ylim(2)+1e-3)
    warning('Mode %s: P_L falls outside fixed [%g,%g] axis; consider cfg.mp_ylim.', ...
        r.mode,cfg.mp_ylim(1),cfg.mp_ylim(2));
end
end

function str=pretty_name(mode)
switch lower(mode)
    case 'combined',        str='Full strain response';
    case 'band_shift_only', str='Scalar band-edge response';
    case 'kinetic_soc_only',str='Hopping and Rashba SOC modulation';
    case 'fixed_onsite_artifact',    str='Fixed-onsite discretization artifact';
    otherwise,             str=strrep(mode,'_',' ');
end
end

function save_three_formats(fig,base)
exportgraphics(fig,[base '.png'],'Resolution',300);
exportgraphics(fig,[base '.pdf'],'ContentType','vector');
savefig(fig,[base '.fig']);
end
