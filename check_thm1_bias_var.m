%% verify_bias_variance_spikes.m
% Monte Carlo verification of Lemma 1 against Theorem 1, for gamma > 1.
%
% Exactly two figures are created:
%   Figure 1: conditional bias, with bounded/divergent spike panels.
%   Figure 2: conditional variance, with the same two panels.
%
% Each replication computes the EXACT conditional quantities in Lemma 1.
% Monte Carlo randomness is over X only; y, training noise and test data
% do not need to be simulated. The shaded bands describe dispersion
% across individual random designs, NOT confidence intervals for the mean.
clear; clc;

%% 1. Settings
rng(20261124, 'twister');

gamma0 = 2;                       % Fixed limiting aspect ratio, greater than 1
n_list = [50, 100, 200, 400, 800];
R = 200;                          % Monte Carlo replications at each n

M = 5;
sigma2 = 1;                       % Noise VARIANCE
SNR = 5;                          % Manuscript convention: ||beta||^2 / sigma2
r2 = SNR * sigma2;
b = ones(M, 1);                   % b_i = <u_i,beta> = 1
q = b.^2;

alpha_bounded = [30; 20; 15; 12; 10];
c = [1; 0.9; 0.8; 0.7; 0.6];
kappa = 1;                        % alpha_i(p) = c_i * p^kappa

save_results = true;
save_pdf = true;                  % Optional vector PDF copies of the two plots

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end
output_dir = fullfile(script_dir, 'bias_variance_validation_results');

assert(isscalar(gamma0) && gamma0 > 1, 'gamma0 must be greater than 1.');
assert(all(n_list > 0) && all(n_list == floor(n_list)) && ...
       all(diff(n_list) > 0), 'n_list must contain increasing positive integers.');
assert(R >= 20 && R == floor(R), 'Use an integer R of at least 20.');
assert(sigma2 > 0, 'sigma2 must be positive.');
assert(numel(alpha_bounded) == M && numel(c) == M, ...
    'Both spike vectors must contain exactly M entries.');
assert(kappa > 0 && all(c > 0), ...
    'Divergent spikes require kappa > 0 and c_i > 0.');
assert(abs(sum(b.^2) - r2) < 1e-12 * max(1, r2), ...
    'This script assumes beta is fully in the spike subspace: b''*b = SNR*sigma2.');

% Choose U = I_p. For every p, beta = [b; zeros(p-M,1)], and
% Sigma = diag([alpha; ones(p-M,1)]). Thus ||beta||^2 = 5 throughout.
% p grows with n; keeping p fixed would not test proportional asymptotics.
p_list = round(gamma0 * n_list);
gamma_n = p_list ./ n_list;
assert(all(p_list > n_list) && all(p_list > M), ...
    'Every dimension must satisfy p > n and p > M.');

K = numel(n_list);
num_cases = 2;
case_names = {'Bounded spikes', 'Divergent spikes'};

% Raw array dimensions: replication x sample size x covariance case.
B_samples = zeros(R, K, num_cases);
V_samples = zeros(R, K, num_cases);
B_theory = zeros(K, num_cases);
V_theory = zeros(K, num_cases);

fprintf('Fixed gamma0 = %.4g; %d replications at each sample size.\n', gamma0, R);
fprintf('Computing conditional bias and variance directly from Lemma 1.\n');
t_start = tic;

%% 2. Exact conditional quantities for each random design
for k = 1:K
    n = n_list(k);
    p = p_list(k);
    g = gamma_n(k);               % Use the actual p/n if rounding occurs
    eye_n = eye(n);

    alpha_cases = [alpha_bounded, c * p^kappa];
    assert(all(alpha_cases(:) > 1 + sqrt(g)), ...
        'The manuscript requires every spike to exceed 1 + sqrt(p/n).');

    for s = 1:num_cases
        alpha = alpha_cases(:,s);

        % Theorem 1 / Remark 4. Here r2 - sum(q) = 0.
        % The divergent-spike target depends on n through p and alpha(p).
        B_theory(k,s) = (1 - 1/g) * (r2 - sum(q)) + ...
            sum(q .* alpha * g * (g - 1) ./ (alpha + g - 1).^2);
        V_theory(k,s) = sigma2 / (g - 1);
    end

    fprintf('n = %4d, p = %4d, gamma = %.4f; completed replications: ', n, p, g);
    report_every = max(1, ceil(R/5));

    for rep = 1:R
        % The same underlying standard Gaussian design is shared by the
        % bounded/divergent cases within a replication.
        Z1 = randn(n, M);
        Z2 = randn(n, p - M);
        G_bulk = Z2 * Z2';

        for s = 1:num_cases
            alpha = alpha_cases(:,s);
            X_spike = bsxfun(@times, Z1, sqrt(alpha).');

            % X = [X_spike, Z2], G = X*X'. Work with n-by-n matrices,
            % rather than forming a p-by-p pseudoinverse or projection.
            G = G_bulk + X_spike * X_spike';
            G = (G + G') / 2;     % Remove only roundoff asymmetry; no ridge
            [L, chol_flag] = chol(G, 'lower');
            if chol_flag ~= 0
                error('Cholesky factorization failed at n=%d, rep=%d, case=%d.', ...
                    n, rep, s);
            end

            H = L' \ (L \ X_spike);  % H = G^{-1} X_spike
            w = H * b;               % w = G^{-1} X beta

            % Exact bias: d = Pi*beta = beta - X' G^{-1} X beta,
            % and B_X = d' Sigma d. Evaluate its two coordinate blocks.
            d_spike = b - X_spike' * w;
            d_bulk = -Z2' * w;
            B_samples(rep,k,s) = sum(alpha .* d_spike.^2) + sum(d_bulk.^2);

            % Exact variance:
            % V_X = sigma2 * [tr(G^{-1})
            %       + sum_i (alpha_i-1) ||G^{-1} x_i||^2].
            % The 1/n in Lemma 1 cancels because
            % pinv(X'X/n) = n * pinv(X'X). Do NOT add another 1/n.
            L_inv = L \ eye_n;
            trace_inv_G = sum(L_inv(:).^2);
            spike_column_norm2 = sum(H.^2, 1).';
            V_samples(rep,k,s) = sigma2 * (trace_inv_G + ...
                sum((alpha - 1) .* spike_column_norm2));
        end

        if mod(rep, report_every) == 0 || rep == R
            fprintf('%d ', rep);
        end
    end
    fprintf('\n');
end

fprintf('Simulation finished in %.1f seconds.\n', toc(t_start));

%% 3. Means, across-design quantile bands and errors relative to theory
B_mean = reshape(mean(B_samples, 1), K, num_cases);
V_mean = reshape(mean(V_samples, 1), K, num_cases);

% Empirical 5th and 95th percentiles by order statistics; no toolbox needed.
% These are ranges of individual conditional quantities, not mean CIs.
lower_index = max(1, ceil(0.05 * R));
upper_index = min(R, ceil(0.95 * R));
B_sorted = sort(B_samples, 1);
V_sorted = sort(V_samples, 1);
B_lower = reshape(B_sorted(lower_index,:,:), K, num_cases);
B_upper = reshape(B_sorted(upper_index,:,:), K, num_cases);
V_lower = reshape(V_sorted(lower_index,:,:), K, num_cases);
V_upper = reshape(V_sorted(upper_index,:,:), K, num_cases);

B_RMSE = zeros(K, num_cases);
V_RMSE = zeros(K, num_cases);
for s = 1:num_cases
    B_error = bsxfun(@minus, B_samples(:,:,s), B_theory(:,s).');
    V_error = bsxfun(@minus, V_samples(:,:,s), V_theory(:,s).');
    B_RMSE(:,s) = sqrt(mean(B_error.^2, 1)).';
    V_RMSE(:,s) = sqrt(mean(V_error.^2, 1)).';
end

% Monte Carlo standard errors quantify precision of the estimated means;
% they are saved in the table but are NOT the shaded dispersion bands.
B_mean_SE = reshape(std(B_samples, 0, 1), K, num_cases) / sqrt(R);
V_mean_SE = reshape(std(V_samples, 0, 1), K, num_cases) / sqrt(R);

model_column = [repmat(case_names(1), K, 1); repmat(case_names(2), K, 1)];
summary_table = table(model_column, repmat(n_list(:), num_cases, 1), ...
    repmat(p_list(:), num_cases, 1), repmat(gamma_n(:), num_cases, 1), ...
    B_theory(:), B_mean(:), B_lower(:), B_upper(:), B_RMSE(:), B_mean_SE(:), ...
    V_theory(:), V_mean(:), V_lower(:), V_upper(:), V_RMSE(:), V_mean_SE(:), ...
    'VariableNames', {'Model', 'n', 'p', 'Gamma', ...
    'BiasTheory', 'BiasMean', 'BiasQ05', 'BiasQ95', 'BiasRMSE', 'BiasMeanSE', ...
    'VarianceTheory', 'VarianceMean', 'VarianceQ05', 'VarianceQ95', ...
    'VarianceRMSE', 'VarianceMeanSE'});

disp(summary_table(:, {'Model', 'n', 'p', 'BiasTheory', 'BiasMean', ...
    'BiasRMSE', 'VarianceTheory', 'VarianceMean', 'VarianceRMSE'}));
fprintf(['RMSE is computed across individual designs relative to the theorem target.\n' ...
         'Finite Monte Carlo estimates need not improve monotonically at every n.\n']);

%% 4. Figure 1: conditional bias versus sample size
band_colors = [0.84, 0.91, 0.96; 0.98, 0.89, 0.84];
mean_colors = [0.00, 0.447, 0.698; 0.835, 0.369, 0.00];
theory_color = [0.15, 0.15, 0.15];
n_tick_labels = arrayfun(@num2str, n_list, 'UniformOutput', false);

fig_bias = figure('Color', 'w', 'Name', 'Bias convergence', ...
    'Position', [80, 100, 1150, 480]);

for s = 1:num_cases
    subplot(1,2,s);
    hold on;
    h_band = fill([n_list, fliplr(n_list)], ...
        [B_lower(:,s).', fliplr(B_upper(:,s).')], ...
        band_colors(s,:), 'EdgeColor', 'none');
    h_theory = plot(n_list, B_theory(:,s), '--', ...
        'Color', theory_color, 'LineWidth', 2.0);
    h_mean = plot(n_list, B_mean(:,s), '-o', ...
        'Color', mean_colors(s,:), 'LineWidth', 1.7, ...
        'MarkerSize', 6, 'MarkerFaceColor', 'w');

    set(gca, 'XScale', 'log', 'XTick', n_list, 'XTickLabel', n_tick_labels, ...
        'FontName', 'Times New Roman', 'FontSize', 12, 'LineWidth', 1);
    xlim([n_list(1)/1.12, n_list(end)*1.12]);
    bias_top = max([B_upper(:,s); B_mean(:,s); B_theory(:,s); eps]);
    ylim([0, 1.24 * bias_top]);
    xlabel('Sample size n');
    ylabel('Conditional bias');
    title(sprintf('%s (\\gamma = %g)', case_names{s}, gamma0));
    legend([h_mean, h_theory, h_band], ...
        {'Monte Carlo mean', 'Theorem 1 target', '90% Monte Carlo range'}, ...
        'Location', 'best', 'FontSize', 10);
    grid on; box on;
end

%% 5. Figure 2: conditional variance versus sample size
% Use identical y-limits in the two panels, including all displayed targets.
variance_bottom = min([V_lower(:); V_mean(:); V_theory(:)]);
variance_top = max([V_upper(:); V_mean(:); V_theory(:)]);
variance_span = max(variance_top - variance_bottom, 0.05);
variance_limits = [max(0, variance_bottom - 0.10 * variance_span), ...
                   variance_top + 0.22 * variance_span];

fig_variance = figure('Color', 'w', 'Name', 'Variance convergence', ...
    'Position', [120, 140, 1150, 480]);

for s = 1:num_cases
    subplot(1,2,s);
    hold on;
    h_band = fill([n_list, fliplr(n_list)], ...
        [V_lower(:,s).', fliplr(V_upper(:,s).')], ...
        band_colors(s,:), 'EdgeColor', 'none');
    h_theory = plot(n_list, V_theory(:,s), '--', ...
        'Color', theory_color, 'LineWidth', 2.0);
    h_mean = plot(n_list, V_mean(:,s), '-o', ...
        'Color', mean_colors(s,:), 'LineWidth', 1.7, ...
        'MarkerSize', 6, 'MarkerFaceColor', 'w');

    set(gca, 'XScale', 'log', 'XTick', n_list, 'XTickLabel', n_tick_labels, ...
        'FontName', 'Times New Roman', 'FontSize', 12, 'LineWidth', 1);
    xlim([n_list(1)/1.12, n_list(end)*1.12]);
    ylim(variance_limits);
    xlabel('Sample size n');
    ylabel('Conditional variance');
    title(sprintf('%s (\\gamma = %g)', case_names{s}, gamma0));
    legend([h_mean, h_theory, h_band], ...
        {'Monte Carlo mean', 'Theorem 1 target', '90% Monte Carlo range'}, ...
        'Location', 'best', 'FontSize', 10);
    grid on; box on;
end

%% 6. Save the two figures, raw samples and numerical summary
if save_results
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    print(fig_bias, fullfile(output_dir, 'bias_convergence.png'), '-dpng', '-r300');
    print(fig_variance, fullfile(output_dir, 'variance_convergence.png'), '-dpng', '-r300');

    if save_pdf
        % Explicit page size avoids clipping a wide two-panel figure.
        pdf_size = [11.5, 4.8];
        set(fig_bias, 'PaperUnits', 'inches', 'PaperSize', pdf_size, ...
            'PaperPosition', [0, 0, pdf_size]);
        set(fig_variance, 'PaperUnits', 'inches', 'PaperSize', pdf_size, ...
            'PaperPosition', [0, 0, pdf_size]);
        print(fig_bias, fullfile(output_dir, 'bias_convergence.pdf'), '-dpdf', '-painters');
        print(fig_variance, fullfile(output_dir, 'variance_convergence.pdf'), '-dpdf', '-painters');
    end

    config = struct('gamma0', gamma0, 'n_list', n_list, 'p_list', p_list, ...
        'gamma_n', gamma_n, 'R', R, 'M', M, 'sigma2', sigma2, 'SNR', SNR, ...
        'b', b, 'alpha_bounded', alpha_bounded, 'c', c, 'kappa', kappa, ...
        'seed', 20261124, 'band_percentiles', [5, 95]);

    save(fullfile(output_dir, 'bias_variance_results.mat'), 'config', ...
        'B_samples', 'V_samples', 'B_theory', 'V_theory', ...
        'B_mean', 'V_mean', 'B_lower', 'B_upper', 'V_lower', 'V_upper', ...
        'B_RMSE', 'V_RMSE', 'B_mean_SE', 'V_mean_SE', 'summary_table');
    writetable(summary_table, fullfile(output_dir, 'convergence_summary.csv'));

    fprintf('Figures, raw samples and summary saved to:\n%s\n', output_dir);
end



