% Evaluate one coefficient in the Zeeman-field scan.
% This script is invoked by run_Cseries_Energy_spectrum_MPOL_plot.m.
% The caller supplies Cscan_cfg and collects the computed arrays.
% The workspace is shared with the calling script.
% Run the coefficient scan from the parent script.
if ~exist('Cscan_cfg','var') || ~isstruct(Cscan_cfg)
    error('Run run_Cseries_Energy_spectrum_MPOL_plot, not this helper directly.');
end
% =========================================================================
% Energy_spectrum_MPOL_plot_one_C.m -- Single-coefficient field sweep
%
% Calculates as a function of Zeeman field:
%   - finite-size excitation scale xi, twice the second positive BdG energy,
%   - manuscript spectral separation xi=2*E2 (second positive BdG energy),
%   - Majorana polarization on the left/right halves,
%   - P_L^* P_R,
%   - full BdG spectrum.
%
% The strain model and conventions are identical to Wavefunction_plot.m.
% =========================================================================

%% Section 1: Input parameters
[as, t0, alpha0, delta, N] = paramset(0);
mu = Cscan_cfg.mu_meV;
hc = sqrt(mu^2 + delta^2);

% Maximum site strain expressed as a dimensionless fraction.
% 0.01 = 1%, 0.03 = 3% prescribed local strain scale.
epsilon0 = Cscan_cfg.epsilon0;
% Normalized profiles: s_i=(i-1)/(N-1), linear=epsilon0*s_i,
% symmetric=2*epsilon0*abs(s_i-1/2). Exact site-endpoint normalization.
profile_flag = Cscan_cfg.profile_flag;

% The coefficient scan accepts 'combined' or 'band_shift_only'.
study_mode = Cscan_cfg.study_mode;

strain_opts.gamma_t = Cscan_cfg.gamma_t;
strain_opts.beta_t2 = 0.0;
strain_opts.gamma_alpha = Cscan_cfg.gamma_alpha;
strain_opts.beta_alpha2 = 0.0;

% Scalar band-edge channel.  'manuscript_reference' -> Ceps1=2*t0, Ceps2=0.
% For a custom phenomenological response, choose 'custom' and set Ceps1.
strain_opts.scalar_response = 'custom';  % chosen C is NOT overwritten
strain_opts.Ceps1_meV = Cscan_cfg.Ceps1_meV;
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

hvals = Cscan_cfg.hvals;
HH = linspace(hc*Cscan_cfg.hc_limits(1), hc*Cscan_cfg.hc_limits(2), hvals);

%% Section 3: Disorder
disorder_flag = Cscan_cfg.disorder_flag; % 'clean', 'stored', or 'generated'

switch lower(disorder_flag)
    case 'clean'
        dmu_dis = VIMP_stored(0);

    case 'stored'
        disorder_configuration = Cscan_cfg.stored_configuration;
        dmu_dis = VIMP_stored(disorder_configuration);

    case 'generated'
        V0 = Cscan_cfg.V0_meV;          % meV
        lambda_dis = Cscan_cfg.lambda_dis_nm;   % nm
        nd = Cscan_cfg.nd_per_um;           % impurities per micrometer
        seed = Cscan_cfg.seed;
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

%% Section 6: Plot the finite-size energy scales and polarization
plot_output_dir = Cscan_cfg.single_output_dir;
save_figures = Cscan_cfg.save_figures;
fs_axis=17; fs_label=23; lw=2;
fig_energy = Cseries7_plot_energy_individual(HH,Esplit,xi,MPx_L, ...
    delta,Cscan_cfg.Ceps1_meV,Cscan_cfg);

%% Section 7: Full BdG spectrum, lowest pair highlighted
if Cscan_cfg.make_full_spectrum
fig_spectrum = figure('Color','w','Name',sprintf('Full BdG spectrum: C = %.4f meV',Cscan_cfg.Ceps1_meV), ...
    'NumberTitle','off','Units','pixels','Position',[180 150 1060 610]);
ax2 = axes('Parent',fig_spectrum,'Position',[0.115 0.16 0.83 0.77]);
% Highlight the lowest particle-hole pair in the BdG spectrum.
plot(ax2,HH./delta,E./delta,'Color',[0.68 0.68 0.68], ...
    'LineWidth',0.45);
hold(ax2,'on');
pLowest = plot(ax2,HH./delta,E1./delta, ...
    'Color',[0.83 0.12 0.12],'LineWidth',1.8);
plot(ax2,HH./delta,-E1./delta, ...
    'Color',[0.83 0.12 0.12],'LineWidth',1.8);
xlim(ax2,[min(HH./delta) max(HH./delta)]);
ylim(ax2,[-2 2]);
xlabel(ax2,'$h/\Delta$','FontSize',fs_label,'Interpreter','latex');
ylabel(ax2,'$E/\Delta$','FontSize',fs_label,'Interpreter','latex');
set(ax2,'LineWidth',2,'FontName','Times New Roman', ...
    'FontSize',fs_axis,'Box','on');
legend(ax2,pLowest,{'Lowest positive/negative pair'}, ...
    'Location','northeast','Box','off','FontSize',14);
end % optional full-spectrum figure

if save_figures
    if ~exist(plot_output_dir,'dir')
        mkdir(plot_output_dir);
    end
    Cseries7_export(fig_energy,fullfile(plot_output_dir,'Energy_Polarization'),450);
    if Cscan_cfg.make_full_spectrum
        Cseries7_export(fig_spectrum,fullfile(plot_output_dir,'Full_BdG_Spectrum'),350);
    end
end


%% Section 8: Save the arrays for this coefficient and close figures if requested
if Cscan_cfg.save_data
    if ~exist(plot_output_dir,'dir'), mkdir(plot_output_dir); end
    save(fullfile(plot_output_dir,'Energy_Polarization_data.mat'), ...
         'HH','delta','mu','epsilon0','profile_flag','study_mode', ...
         'strain_opts','E1','Eexc','xi','Esplit','level_spacing', ...
         'MPx_L','MPx_R','MP_product','E','Cscan_cfg');
end
if Cscan_cfg.close_figures_after_save
    close(fig_energy);
    if Cscan_cfg.make_full_spectrum, close(fig_spectrum); end
end
