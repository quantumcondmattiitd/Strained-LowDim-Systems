clc
clear
% =========================================================================
% Energy_spectrum_MPOL_plot.m -- STRAIN-DEPENDENT BdG MODEL
%
% Calculates as a function of Zeeman field:
%   - near-zero +/- pair splitting deltaE,
%   - finite-size excitation scale xi, twice the second positive BdG energy,
%   - Majorana polarization on the left/right halves,
%   - P_L^* P_R,
%   - full BdG spectrum,
%   - level spacing E2 - E1.
%
% The strain model and conventions are identical to Wavefunction_plot.m.
% =========================================================================

%% Section 1: Input parameters
[as, t0, alpha0, delta, N] = paramset(0);
mu = 3.3333*delta;
hc = sqrt(mu^2 + delta^2);

% Maximum site strain expressed as a dimensionless fraction.
% 0.01 = 1%, 0.03 = 3% prescribed local strain scale.
epsilon0 = 0.029;
% Normalized profiles: s_i=(i-1)/(N-1), linear=epsilon0*s_i,
% symmetric=2*epsilon0*abs(s_i-1/2). Exact site-endpoint normalization.
profile_flag = 'both';

% Manuscript channels: 'band_shift_only', 'kinetic_soc_only' and 'combined'.
study_mode = 'combined';

strain_opts.gamma_t = 1.0;
strain_opts.beta_t2 = 0.0;
strain_opts.gamma_alpha = 1.0;
strain_opts.beta_alpha2 = 0.0;

% Scalar band-edge channel.  'manuscript_reference' -> Ceps1=2*t0, Ceps2=0.
% For a custom phenomenological response, choose 'custom' and set Ceps1.
strain_opts.scalar_response = 'manuscript_reference';
strain_opts.Ceps1_meV = 100.0; % used only for 'custom'
strain_opts.Ceps2_meV = 0.0;

%% Section 2: Build the strain model
strain_model = build_strain_model_1D(N,t0,alpha0,epsilon0, ...
                                     profile_flag,study_mode,strain_opts);
t_bond = strain_model.t_bond;
alpha_bond = strain_model.alpha_bond;
kinetic_diag = strain_model.kinetic_diag;
Vstrain = strain_model.Vstrain;


fprintf('Study mode                        : %s\n',strain_model.study_mode);
fprintf('epsilon0                          : %.6f = %.3f %%\n',epsilon0,100*epsilon0);
fprintf('Actual max site strain            : %.6f = %.3f %%\n', ...
        strain_model.epsilon_max_actual,100*strain_model.epsilon_max_actual);
fprintf('Ceps1 / Ceps2                     : %.6f / %.6f meV\n', ...
        strain_model.Ceps1_meV,strain_model.Ceps2_meV);
fprintf('Maximum |V_strain|                : %.6f meV\n',max(abs(Vstrain)));

hvals = 106;
HH = linspace(hc*0.05,4.01*hc,hvals);

%% Section 3: Disorder
disorder_flag = 'clean'; % 'clean', 'stored', or 'generated'

switch lower(disorder_flag)
    case 'clean'
        dmu_dis = VIMP_stored(0);

    case 'stored'
        disorder_configuration = 4;
        dmu_dis = VIMP_stored(disorder_configuration);

    case 'generated'
        V0 = 2.0;          % meV
        lambda_dis = 10;   % nm
        nd = 20;           % impurities per micrometer
        seed = 1;
        dmu_dis = VIMP_generate(N,as,V0,lambda_dis,nd,seed);

    otherwise
        error('Invalid disorder_flag. Use clean, stored, or generated.');
end

% Disorder enters through the explicit scalar-potential convention.
Vdis = -dmu_dis;
Vscalar = Vdis + Vstrain;

%% Section 4: Allocate outputs
E = zeros(hvals,4*N);
E1 = zeros(1,hvals);
Eexc = zeros(1,hvals); % E2, retained as the positive excitation energy
xi = zeros(1,hvals);   % Finite-size excitation scale xi = 2*E2.
level_spacing = zeros(1,hvals);
Esplit = zeros(1,hvals);

sites = N/2;
MPx_L = zeros(1,hvals);
MPx_R = zeros(1,hvals);
MP_product = zeros(1,hvals);

omg = 0;
PMX = zeros(hvals,N);
PMY = zeros(hvals,N);

%% Section 5: Zeeman-field sweep
for ih = 1:hvals
    fprintf('h index %d / %d\n',ih,hvals);
    h = HH(ih);

    H = matrix_H_1Dnanowire(N,t_bond,alpha_bond,kinetic_diag, ...
                            mu,Vscalar,delta,h);
    % Diagonalize the open-boundary BdG Hamiltonian.
    [vec,val] = eig(H);
    [d,idx_sort] = sort(real(diag(val)),'ascend');
    vec = vec(:,idx_sort);
    E(ih,:) = d.';

    % Positive energies after sorting:
    E1(ih) = d(2*N+1);                 % lowest positive energy
    Eexc(ih) = d(2*N+2);               % second positive energy; finite-size
                                        % excitation scale above the near-zero pair
    % The second particle-hole pair has separation xi = E2 - (-E2).
    % This measures the full particle-hole spectral separation in a finite
    % wire; it is not automatically equal to a bulk quasiparticle gap.
    xi(ih) = 2*Eexc(ih);
    level_spacing(ih) = Eexc(ih)-E1(ih);
    Esplit(ih) = d(2*N+1)-d(2*N);       % +/- near-zero pair splitting

    % Majorana-polarization components in basis
    % (u_up, u_down, v_down, v_up).
    uup = zeros(4*N,N);
    udo = zeros(4*N,N);
    vup = zeros(4*N,N);
    vdo = zeros(4*N,N);
    for jj = 1:4*N
        for nn = 1:N
            ii = (nn-1)*4 + 1;
            uup(jj,nn) = vec(ii,jj);
            udo(jj,nn) = vec(ii+1,jj);
            vdo(jj,nn) = vec(ii+2,jj);
            vup(jj,nn) = vec(ii+3,jj);
        end
    end

    gauss = exp(-(omg-d).^2./(delta/25)^2).';

    for nn = 1:N
        for ii = 1:4*N
            zmp = udo(ii,nn).*conj(vdo(ii,nn)) - ...
                  uup(ii,nn).*conj(vup(ii,nn));
            PMX(ih,nn) = PMX(ih,nn) + gauss(ii).*2.*real(zmp);
            PMY(ih,nn) = PMY(ih,nn) + gauss(ii).*2.*imag(zmp);
        end
    end

    MPx_L(ih) = sum(PMX(ih,1:sites));
    MPx_R(ih) = sum(PMX(ih,N-sites+1:N));
    MP_product(ih) = conj(MPx_L(ih))*MPx_R(ih);
end

%% Section 6: Energy splitting, finite-size separation, and polarization
% Display conventions for the field-dependent observables.
%   E_split / Delta : BLUE solid, left axis
%   xi=2*E2 / Delta: BLUE dash-dot, left axis
%   P_L             : RED solid, right axis
%   Font: Times New Roman bold (29 pt ticks, 30 pt axis labels)
%   No heading; MATLAB default on-screen figure window dimensions.
% Both figures use the same field grid.
lw = 2;
fs_axis = 29;  % Left/right y-axis tick numbers (and x-axis ticks).
fs_label = 30;
font_name = 'Times New Roman';
axis_width = 3;
blue = [0 0 1];
red = [1 0 0];

% Fixed limits/ticks: same convention as the individual C-series figures.
energy_ylim = [0 2.5];
energy_ticks = 0:0.5:2.5;
mp_ylim = [-1 0];
mp_ticks = [-1 -0.5 0];

% Set either flag to true to display the corresponding legend.
show_energy_legend = false;
show_spectrum_legend = false;
save_figures = false;            % set true to export high-resolution plots
plot_output_dir = 'spectrum_figures';

% Use the default MATLAB figure-window size.
fig_energy = figure('Color','w', ...
    'Name','Finite-size energy and polarization', 'NumberTitle','off');
ax1 = axes('Parent',fig_energy, ...
    'Position',[0.15 0.18 0.72 0.73]);

% Left axis: both energy curves in blue.
yyaxis(ax1,'left');
pSplit = plot(ax1,HH./delta,Esplit./delta, ...
    'Color',blue,'LineStyle','-','LineWidth',lw);
hold(ax1,'on');
pExc = plot(ax1,HH./delta,xi./delta, ...
    'Color',blue,'LineStyle','-.','LineWidth',lw);
ylim(ax1,energy_ylim);
yticks(ax1,energy_ticks);
yl = ylabel(ax1,'$E/\Delta$', ...
    'Interpreter','latex','FontName',font_name,'FontSize',fs_label);
yl.Color = blue;

% Right axis: Majorana polarization in red.
yyaxis(ax1,'right');
pPol = plot(ax1,HH./delta,MPx_L, ...
    'Color',red,'LineStyle','-','LineWidth',lw);
ylim(ax1,mp_ylim);
yticks(ax1,mp_ticks);
yr = ylabel(ax1,'$\mathcal{P}^{l}$', ...
    'Interpreter','latex','FontName',font_name,'FontSize',fs_label);
yr.Color = red;

xlabel(ax1,'$h/\Delta$','Interpreter','latex', ...
    'FontName',font_name,'FontSize',fs_label);
xlim(ax1,[min(HH./delta) max(HH./delta)]);
set(ax1,'LineWidth',axis_width,'FontName',font_name, ...
    'FontSize',fs_axis,'FontWeight','bold','Box','on', ...
    'TickDir','in');
ax1.YAxis(1).Color = blue;
ax1.YAxis(2).Color = red;

% Optional legend: same three observables as in the other energy plots.
if show_energy_legend
    legend(ax1,[pSplit,pExc,pPol], ...
        {'$\delta E$','$\xi$','$\mathcal{P}^{l}$'}, ...
        'Interpreter','latex','FontName',font_name, ...
        'FontSize',15,'Location','best','Box','off');
end

% Warn if a fixed publication axis hides part of the computed data.
if any(Esplit./delta > energy_ylim(2) | xi./delta > energy_ylim(2))
    warning('Energy values exceed the fixed left-axis limit 2.5 Delta and are clipped.');
end
if any(MPx_L < mp_ylim(1) | MPx_L > mp_ylim(2))
    warning('Some P_L values lie outside [-1,0] and are clipped from view.');
end

%% Section 7: Full BdG spectrum (matched typography and window size)
fig_spectrum = figure('Color','w','Name','Full BdG energy spectrum', ...
    'NumberTitle','off');
ax2 = axes('Parent',fig_spectrum,'Position',[0.15 0.18 0.78 0.73]);
% Full spectrum: neutral background with the lowest +/- pair highlighted.
plot(ax2,HH./delta,E./delta,'Color',[0.67 0.67 0.67], ...
    'LineWidth',0.5);
hold(ax2,'on');
pLowest = plot(ax2,HH./delta,E1./delta, ...
    'Color',blue,'LineWidth',lw);
plot(ax2,HH./delta,-E1./delta, ...
    'Color',blue,'LineWidth',lw);
xlim(ax2,[min(HH./delta) max(HH./delta)]);
ylim(ax2,[-2 2]);
xlabel(ax2,'$h/\Delta$','FontSize',fs_label, ...
    'FontName',font_name,'Interpreter','latex');
ylabel(ax2,'$E/\Delta$','FontSize',fs_label, ...
    'FontName',font_name,'Interpreter','latex');
set(ax2,'LineWidth',axis_width,'FontName',font_name, ...
    'FontSize',fs_axis,'FontWeight','bold','Box','on', ...
    'TickDir','in');
if show_spectrum_legend
    legend(ax2,pLowest,{'Lowest particle-hole pair'}, ...
        'Location','northeast','Box','off', ...
        'FontName',font_name,'FontSize',14);
end

if save_figures
    if ~exist(plot_output_dir,'dir'), mkdir(plot_output_dir); end
    exportgraphics(fig_energy, ...
        fullfile(plot_output_dir,'Energy_Polarization.png'),'Resolution',450);
    exportgraphics(fig_energy, ...
        fullfile(plot_output_dir,'Energy_Polarization.pdf'),'ContentType','vector');
    savefig(fig_energy,fullfile(plot_output_dir,'Energy_Polarization.fig'));
    exportgraphics(fig_spectrum, ...
        fullfile(plot_output_dir,'Full_BdG_Spectrum.png'),'Resolution',450);
    exportgraphics(fig_spectrum, ...
        fullfile(plot_output_dir,'Full_BdG_Spectrum.pdf'),'ContentType','vector');
    savefig(fig_spectrum,fullfile(plot_output_dir,'Full_BdG_Spectrum.fig'));
end
