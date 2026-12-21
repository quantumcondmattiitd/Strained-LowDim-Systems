% RUN_CSERIES_WAVEFUNCTION_PLOT_ALL4
% Majorana-component densities and M(x) at fixed Zeeman field.
% Generate individual wavefunction and local M(x) panels for each coefficient.
% Hold mu, h, epsilon0, strain profile, response parameters and disorder fixed.
% For a single coefficient, set cfg.make_overview = false before running.
% For Figs. 19 and 20, select the seven values below and cfg.epsilon0 = 0.02.
%
% MATLAB R2023b: run this file from its own folder.
clear; clc;
[as,t0,alpha0,Delta,N] = paramset(0);

%% ================= SETTINGS TO EDIT ===============================
cfg.epsilon0 = 0.025;                   % Maximum site strain as a fraction (0.025 = 2.5%).
cfg.mu = 3.3333*Delta;                % fixed chemical potential, meV
cfg.h_over_Delta = 4;               % Zeeman field h = 4*Delta
cfg.profile_flag = 'both';            % 'both' (symmetric) or 'one'
cfg.study_mode = 'combined';          % 'combined' or 'band_shift_only'

% Signed phenomenological scalar band-edge coefficients in meV.
% C_epsilon=2*t0 is the reference coefficient used in the manuscript.
% Seven-value scan for Figs. 19 and 20: t0*[-2 -1 -0.5 0 0.5 1 2].
cfg.C_values_meV = t0*[2];

cfg.gamma_t = 1;
cfg.gamma_alpha = 1;
cfg.disorder_flag = 'stored';             % clean, stored, generated
cfg.stored_configuration = 4;          % only used when stored
cfg.V0_meV = 2.0;                     % generated disorder parameters
cfg.lambda_dis_nm = 10;
cfg.nd_per_um = 30;
cfg.seed = 1;

cfg.save_figures = true;
cfg.save_data = true;
cfg.make_overview = true;             % Requires exactly seven coefficients. Set false for a single coefficient.
cfg.close_figures_after_save = false;
cfg.output_dir = ['Cseries7_Wavefunction_' cfg.study_mode];
cfg.t0_meV = t0; % for LaTeX C/t0 panel labels
%% ==================================================================

if N ~= 400 && strcmpi(cfg.disorder_flag,'stored')
    error('Stored VIMP configurations contain N=400 sites; use clean/generated for other N.');
end
assert(mod(N,2)==0 && N>=4,'Original Majorana polarization convention requires even N >=4.');
assert(isscalar(cfg.h_over_Delta) && isfinite(cfg.h_over_Delta) && cfg.h_over_Delta>0, ...
    'Choose a positive h/Delta.');
assert(~isempty(cfg.C_values_meV) && all(isfinite(cfg.C_values_meV)), ...
    'C_values_meV must be a nonempty finite vector.');
assert(any(strcmpi(cfg.study_mode,{'combined','band_shift_only'})), ...
    'C scan supports combined and band_shift_only.');

% Use the same disorder realization for all coefficients.
switch lower(cfg.disorder_flag)
    case 'clean'
        dmu_dis = zeros(1,N);
    case 'stored'
        dmu_dis = VIMP_stored(cfg.stored_configuration);
    case 'generated'
        dmu_dis = VIMP_generate(N,as,cfg.V0_meV, ...
             cfg.lambda_dis_nm,cfg.nd_per_um,cfg.seed);
    otherwise
        error('Invalid disorder_flag: choose clean, stored, or generated.');
end
% Stored entries represent chemical-potential variations.
% The electron onsite term uses Vdis = -dmu_dis.
Vdis = -reshape(dmu_dis,1,[]);
assert(numel(Vdis)==N,'Disorder vector must have exactly N sites.');

h = cfg.h_over_Delta*Delta;
opts = struct('gamma_t',cfg.gamma_t,'beta_t2',0, ...
              'gamma_alpha',cfg.gamma_alpha,'beta_alpha2',0, ...
              'scalar_response','custom','Ceps1_meV',0,'Ceps2_meV',0);
if ~exist(cfg.output_dir,'dir'), mkdir(cfg.output_dir); end

nC = numel(cfg.C_values_meV);
results = cell(1,nC);
all_wave_max = 0;
fprintf('Wavefunction series: %d C values, N=%d, eps=%.2f%%, h/Delta=%.3f\n', ...
    nC,N,100*cfg.epsilon0,cfg.h_over_Delta);
for ic = 1:nC
    opts.Ceps1_meV = cfg.C_values_meV(ic);
    fprintf('  [%d/%d] Ceps = %.6f meV ...\n',ic,nC,opts.Ceps1_meV);
    r = calculate_Cseries_wavefunction_1D(N,t0,alpha0,Delta, ...
        cfg.mu,h,cfg.epsilon0,cfg.profile_flag,cfg.study_mode, ...
        opts,Vdis);
    r.t0_meV=t0; % plotting annotation only; does not alter calculations
    results{ic} = r;
    all_wave_max = max([all_wave_max,max(r.mjA),max(r.mjB)]);
    fprintf('    E1=%.6g, split/Delta=%.5g, xi/Delta=%.5g, PL=%.5g, PR=%.5g\n', ...
        r.E1,r.deltaE/Delta,r.xi/Delta,r.MP_L,r.MP_R);
    fprintf('    max|Vstrain|=%.6g meV; fraction of sites with M>0=%.4f; zero crossings=%d\n', ...
        r.max_abs_Vstrain,r.topological_fraction_local, ...
        numel(r.mass_zero_crossings_x));
end
all_wave_max = max(1e-12,1.08*all_wave_max);

rows = repmat(struct('Ceps_meV',0,'Vstrain_max_meV',0, ...
    'E1_meV',0,'Split_over_Delta',0,'xi_over_Delta',0, ...
    'MP_Left',0,'MP_Right',0, ...
    'LocalM_positive_fraction',0,'Number_of_local_walls',0),1,nC);
for ic=1:nC
    r=results{ic};
    rows(ic).Ceps_meV = r.Ceps_meV;
    rows(ic).Vstrain_max_meV = r.max_abs_Vstrain;
    rows(ic).E1_meV = r.E1;
    rows(ic).Split_over_Delta = r.deltaE/Delta;
    rows(ic).xi_over_Delta = r.xi/Delta;
    rows(ic).MP_Left = r.MP_L;
    rows(ic).MP_Right = r.MP_R;
    rows(ic).LocalM_positive_fraction = r.topological_fraction_local;
    rows(ic).Number_of_local_walls = numel(r.mass_zero_crossings_x);
end
summary_table = struct2table(rows);
disp(summary_table);
writetable(summary_table,fullfile(cfg.output_dir,'Cepsilon_wavefunction_summary.csv'));

% Generate a pair of aligned panels for each selected coefficient.
for ic=1:nC
    r=results{ic};
    fig=Cseries7_plot_wave_individual(r,[0 all_wave_max],cfg);
    base=fullfile(cfg.output_dir, ...
        sprintf('Wave_C%02d_ratio_%+04.1f',ic,r.Ceps_meV/t0));
    if cfg.save_figures,Cseries7_export(fig,base,450);end
    if cfg.close_figures_after_save,close(fig);end
end

if cfg.make_overview
    % Full-width 2x4 wavefunction and M(x) comparisons + 7x2 paired view.
    % Wavefunction densities share a common unnormalized y-axis; the
    % M(x) overview uses common vertical limits across the seven panels.
    figs=Cseries7_plot_wave_overviews(results,[0 all_wave_max],cfg);
    if cfg.save_figures
        Cseries7_export(figs.wave,fullfile(cfg.output_dir,'Cseries7_Wavefunctions_2x4'),350);
        Cseries7_export(figs.mass,fullfile(cfg.output_dir,'Cseries7_Local_M_2x4'),350);
        Cseries7_export(figs.paired,fullfile(cfg.output_dir,'Cseries7_Paired_Wave_M_7x2'),300);
    end
    if cfg.close_figures_after_save
        close(figs.wave);close(figs.mass);close(figs.paired);
    end
end

if cfg.save_data
    save(fullfile(cfg.output_dir,'all_C_wavefunction_results.mat'), ...
         'results','cfg','summary_table','-v7.3');
end
fprintf('\nFinished: individual figures, overview, CSV and MAT (if enabled).\n');
fprintf('Results directory: %s\n',fullfile(pwd,cfg.output_dir));
