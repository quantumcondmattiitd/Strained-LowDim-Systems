% RUN_CSERIES_ENERGY_SPECTRUM_MPOL_PLOT
% Signed scalar band-edge coefficient scan of the finite-size BdG spectrum.
% For each C_epsilon, plot the near-zero pair splitting, spectral separation
% xi=2*E2, and left-half Majorana polarization as functions of Zeeman field.
% The comparison figure uses the same computed arrays for all coefficients.
% Individual and comparison panels use identical physical parameters,
% strain profiles, disorder realizations, and Zeeman-field grids.
% The full field sweep uses 106 samples; 21 samples may be used for testing.
% The overview layout is defined for seven coefficients.

clear; clc;
[~, t0, ~, Delta, N] = paramset(0);

%% ==================== SETTINGS TO EDIT ================================
% Negative C is allowed: V_strain(x)=C*epsilon(x) reverses its sign.
cfg.epsilon0 = 0.02;               % maximum site strain; 0.02 = 2%
cfg.mu_meV = 3.3333*Delta;         % fixed mu throughout the scan
cfg.profile_flag = 'both';        % 'both' or 'one'
cfg.study_mode = 'combined';      % 'combined' or 'band_shift_only'
cfg.gamma_t = 1.0;
cfg.gamma_alpha = 1.0;

% Signed phenomenological coefficients, C_epsilon/t0 in [-2,2].
% C_epsilon=2*t0 is the reference coefficient used in the manuscript.
C_values_meV = t0*[-2, -1, -0.5, 0, 0.5, 1, 2];

% The reference field is hc = sqrt(mu^2 + Delta^2).
% 106 field samples for the full sweep.
cfg.hvals = 106;  % Number of field samples.
cfg.hc_limits = [0.05, 4.01];

% For stored disorder each coefficient uses the same array.
% For generated disorder each run uses the same seed.
cfg.disorder_flag = 'clean';       % 'clean', 'stored', or 'generated'
cfg.stored_configuration = 4;
cfg.V0_meV = 2.0;
cfg.lambda_dis_nm = 10;
cfg.nd_per_um = 20;
cfg.seed = 1;

cfg.plot_style = 'publication';
cfg.t0_meV = t0;
% Common dual-axis limits and ticks for individual and comparison panels.
cfg.energy_ylim = [0 2.5];
cfg.energy_ticks = 0:0.5:2.5;
cfg.pol_ylim = [-1 0];
cfg.pol_ticks = [-1 -0.5 0];
% Display settings for individual field sweeps.
cfg.individual_show_C_label = true;   % small in-panel coefficient label
cfg.individual_show_legend = false;   % comparison legend in tile 8
cfg.save_figures = true;          % Export PDF, PNG and FIG files for each coefficient.
cfg.save_data = true;             % Save numerical arrays for each coefficient.
cfg.make_full_spectrum = false;   % Set true to include the full BdG spectrum.
cfg.close_figures_after_save = false; % true avoids many figure windows
cfg.output_dir = ['Cseries7_Energy_' cfg.study_mode]; % separate by mode

% Overview figure using the previously computed arrays.
cfg.make_overview = true;
cfg.overview_columns = 4;          % seven coefficients -> 2 x 4 layout
cfg.overview_legend_each_panel = false; % dedicated legend in tile 8
%% ====================================================================

assert(N >= 4 && mod(N,2)==0,'Original MP half-wire convention requires even N >=4.');
assert(isfinite(cfg.epsilon0) && cfg.epsilon0>=0,'Invalid epsilon0.');
assert(cfg.hvals>=2 && numel(cfg.hc_limits)==2 && ...
       cfg.hc_limits(1)>0 && cfg.hc_limits(2)>cfg.hc_limits(1), ...
       'Invalid h sweep settings.');
assert(any(strcmpi(cfg.study_mode,{'combined','band_shift_only'})), ...
       'C scan requires combined or band_shift_only; kinetic_soc_only ignores C.');
assert(~isempty(C_values_meV) && all(isfinite(C_values_meV)) && ...
       numel(unique(C_values_meV))==numel(C_values_meV), ...
       'C_values_meV must contain distinct finite numbers.');

% Validate graphics compatibility before diagonalization.
validate_Cseries_graphics_fix;
if ~exist(cfg.output_dir,'dir'), mkdir(cfg.output_dir); end
fprintf('\nScalar band-edge coefficient scan: %d values (N=%d)\n', ...
    numel(C_values_meV),N);
fprintf('epsilon0=%.3f (%.2f%%), mu/Delta=%.4f, mode=%s, disorder=%s\n', ...
    cfg.epsilon0,100*cfg.epsilon0,cfg.mu_meV/Delta, ...
    cfg.study_mode,cfg.disorder_flag);

% Only small arrays needed for the overview; no full 4N-by-4N matrices stored.
overview_results = repmat(struct('Ceps1_meV',NaN,'HH',[], ...
    'delta',NaN,'Esplit',[],'xi',[],'MPx_L',[]), ...
    1,numel(C_values_meV));

for iC = 1:numel(C_values_meV)
    Cscan_cfg = cfg;
    Cscan_cfg.Ceps1_meV = C_values_meV(iC);
    Cscan_cfg.single_output_dir = fullfile(cfg.output_dir, ...
        sprintf('C_%02d_%09.4f_meV',iC,C_values_meV(iC)));
    fprintf('\n================ C[%d/%d]=%.6f meV =================\n', ...
        iC,numel(C_values_meV),Cscan_cfg.Ceps1_meV);

    % Evaluate the finite-size spectrum for the selected coefficient.
    % Full diagonalization and the same spectral and polarization definitions.
    Energy_spectrum_MPOL_plot_one_C;

    % Collect the computed arrays for
    % plot-only comparison; no second Hamiltonian diagonalization.
    overview_results(iC).Ceps1_meV = Cscan_cfg.Ceps1_meV;
    overview_results(iC).HH = HH(:).';
    overview_results(iC).delta = delta;
    overview_results(iC).Esplit = Esplit(:).';
    overview_results(iC).xi = xi(:).';
    overview_results(iC).MPx_L = MPx_L(:).';
end

if cfg.make_overview
    figOverview = Cseries7_plot_energy_overview(overview_results,cfg);
    if cfg.save_figures
        Cseries7_export(figOverview,fullfile(cfg.output_dir,'Cseries7_Energy_2x4_Comparison'),350);
    end
    if cfg.close_figures_after_save, close(figOverview); end
end
fprintf('\nFinished. Individual coefficient figures are available under %s\n', ...
    cfg.output_dir);
