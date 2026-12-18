%% Compare risk curves under three covariance structures
% SNR = ||beta||^2 / sigma^2 = 5
% M = 5, <u_i,beta> = 1 for i = 1,...,5
%

clear; clc;

%% 1. Parameters
SNR    = 5;
sigma2 = 1;                  % Noise variance
r2     = SNR * sigma2;       % ||beta||^2 = 5

M = 5;
p = 300;

% Alignment with the five spike directions
alignment = ones(M, 1);      % <u_i,beta> = 1
q = alignment.^2;           % Squared projections

% Signal energy in the bulk directions
bulk_energy = r2 - sum(q);   % Equals zero here

assert(bulk_energy >= -1e-12, ...
    'Squared projections cannot sum to more than ||beta||^2.');

bulk_energy = max(bulk_energy, 0);

%% 2. Bounded and divergent spikes

% Case 2: bounded spikes, independent of p
% These illustrative values sum to 87.
alpha_bounded = [30; 20; 15; 12; 10];

% Case 3: divergent spikes
% alpha_i(p) = c_i * p^kappa, with kappa > 0
c = [1; 0.8; 0.6; 0.4; 0.2];
kappa = 1;

alpha_divergent = c * p^kappa;

% false: evaluate alpha_i(p) at the specified p
% true : use the strict limit as p -> Inf at fixed gamma
use_strict_divergent_limit = false;

% For a concrete diagonal model, one may take:
% U = eye(p);
% beta = [ones(M,1); zeros(p-M,1)];
% Sigma_bounded = diag([alpha_bounded; ones(p-M,1)]);
% Sigma_divergent = diag([alpha_divergent; ones(p-M,1)]);
%
% The same beta is also used in the identity covariance case.

assert(p > M && p == floor(p), ...
    'p must be an integer greater than M.');

assert(kappa > 0 && all(c > 0), ...
    'Divergence requires kappa > 0 and c_i > 0.');

assert(numel(alpha_bounded) == M && ...
       numel(alpha_divergent) == M, ...
    'Each spiked case must have exactly M spikes.');

%% 3. Aspect-ratio grid

gamma_max = 10;

% Include gamma = 1, but leave its risk as NaN.
% This prevents MATLAB from connecting the two sides of the pole.
gamma = [linspace(0.05, 0.99, 500), ...
         1, ...
         linspace(1.01, gamma_max, 2000)];

under = gamma < 1;
over  = gamma > 1;

g = gamma(over);

% Check the manuscript's spike condition over the plotting range
threshold = 1 + sqrt(gamma_max);

assert(all(alpha_bounded > threshold) && ...
       all(alpha_divergent > threshold), ...
    'All spikes must exceed 1 + sqrt(gamma_max).');

%% 4. Compute the three theoretical risk curves

% Row 1: identity covariance
% Row 2: bounded spikes
% Row 3: divergent spikes
R = nan(3, numel(gamma));

% ----- gamma < 1: all three risks are identical -----
R_under = sigma2 * gamma(under) ./ (1 - gamma(under));

R(:, under) = repmat(R_under, 3, 1);

% ----- gamma > 1: common variance term -----
V = sigma2 ./ (g - 1);

% Case 1: identity covariance
R(1, over) = r2 * (1 - 1 ./ g) + V;

% Cases 2 and 3: initialize the bulk bias
B_bounded   = bulk_energy * (1 - 1 ./ g);%当前设定下，这项为0，因为设定r^2=\sum<u_i,beta>^2
B_divergent = bulk_energy * (1 - 1 ./ g);%当前设定下，这项为0

% Add bias contributions from the five spike directions
for i = 1:M

    a = alpha_bounded(i);
    B_bounded = B_bounded + ...
        q(i) * a * g .* (g - 1) ./ (a + g - 1).^2;

    a = alpha_divergent(i);
    B_divergent = B_divergent + ...
        q(i) * a * g .* (g - 1) ./ (a + g - 1).^2;

end

% Optional strict divergent-spike limit
if use_strict_divergent_limit

    % At fixed gamma, each spike-bias contribution vanishes
    % as alpha_i(p) -> Inf.
    %
    % Here bulk_energy = 0, so the limiting risk is simply V.
    B_divergent = bulk_energy * (1 - 1 ./ g);

end

R(2, over) = B_bounded   + V;
R(3, over) = B_divergent + V;

%% 5. Plot the three cases in the same coordinate system

fig = figure('Color', 'w', ...
             'Position', [100, 100, 960, 600]);

h1 = plot(gamma, R(1,:), ...
    'k-', 'LineWidth', 2.3);

hold on;

h2 = plot(gamma, R(2,:), ...
    '--', 'Color', [0.00, 0.35, 0.75], ...
    'LineWidth', 2.3);

h3 = plot(gamma, R(3,:), ...
    '-.', 'Color', [0.85, 0.20, 0.10], ...
    'LineWidth', 2.3);

% Limit the displayed interpolation peak to show other differences
y_max = 15;

plot([1, 1], [0, y_max], ...
    ':', 'Color', [0.5, 0.5, 0.5], ...
    'LineWidth', 1.1, ...
    'HandleVisibility', 'off');

text(1.08, 0.94*y_max, '\gamma = 1', ...
    'FontSize', 11, ...
    'Color', [0.4, 0.4, 0.4]);

xlim([0, gamma_max]);
ylim([0, y_max]);

xlabel('\gamma = p/n', 'FontSize', 14);
ylabel('Asymptotic prediction risk', 'FontSize', 14);

title(sprintf('SNR = %g, M = %d, p = %d', ...
    SNR, M, p), 'FontSize', 15);

if use_strict_divergent_limit
    divergent_label = ...
        'Divergent spikes: fixed-\gamma limit';
else
    divergent_label = sprintf( ...
     'Divergent spikes');  % 'Divergent spikes: evaluated at p = %d', p);
   
end

legend([h1, h2, h3], ...
    {'Identity covariance', ...
     'Bounded spikes', ...
     divergent_label}, ...
    'Location', 'northwest', ...
    'FontSize', 11);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'LineWidth', 1);

grid on;
box on;

