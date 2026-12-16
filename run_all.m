% RUN_ALL  Reproduces all results, tables and figures of the article from the public dataset.
% Edit config.m first (dataset and FieldTrip paths). s09 also needs EEGLAB with the ICLabel
% plug-in on the MATLAB path. Runtime: about 40-60 min (most of it in s07 and s09).
% The scripts must run in this order: later scripts read the outputs (output/) of earlier ones.
% Each script runs in its own workspace, so variables of one script cannot affect another.

root = fileparts(mfilename("fullpath"));
addpath(root, fullfile(root, "src"), fullfile(root, "analysis"))

scripts = [
    "s01_online_metrics"                % Table 2, Table S3
    "s02_offline_cross_validation"      % Table 1, Table S2
    "s03_erp_analysis"                  % Figure 6, Table S1; subject-level ERPs used by s10, s12, s13, s15
    "s04_figure_online_metrics"         % Figure 7
    "s05_effect_sizes"                  % effect sizes and CIs (Sections 3.2 and 3.3)
    "s06_cross_posture"                 % Table 3, Figure 8a (offline cross-posture transfer)
    "s07_pseudo_online_transfer"        % Figure 8b,c (simulated online operation)
    "s08_stopping_rule"                 % Table S4 (flashes per selection, stopping rule)
    "s09_early_activity"                % early fronto-central activity: ICA/ICLabel, causal filters
    "s10_cluster_permutation"           % Figures 3-5, Figure S2 (cluster-based permutation tests)
    "s11_figure_early_activity"         % Figure S3
    "s12_filter_rhythm_latency"         % stimulation rhythm (SSVEP), pass band and ERP latencies
    "s13_figure_rhythm_latency"         % Figure S4
    "s14_band_comparison"               % classification with alternative pass bands (Section 3.2)
    "s15_figure_S1_topo"                % Figure S1
    "s16_figure_transfer"               % Figure 8
    "s17_artifacts_separability_order"  % Table S5, artifact indices and posture-order analysis
    ];

for k = 1:numel(scripts)
    fprintf("\n===== %s =====\n", scripts(k));
    runIsolated(scripts(k));
    close all
end

function runIsolated(name)
% Runs a script in the workspace of this function, so that it starts from a clean state.
eval(name);
end
