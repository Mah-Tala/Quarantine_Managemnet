clc; clear all; close all;

% Target cost and weights
load('../../Datasets/Massachusetts_county/April/optimal_values.mat', ...
     'z_a','z_s','optimal_economic_cost');

z = [z_a(:); z_s(:)];          % 2n x 1
sumz = sum(z);

% Feasibility check: with q in [0,1), v = 1./(1-q) >= 1, so cost >= sum(z)
if optimal_economic_cost < sumz
    error('Target cost < sum(z); not achievable with q in [0,1).');
end

% Random positive direction w, then pick K so that z' (1 + K w) = target cost
w = rand(numel(z),1);          % >= 0
den = z' * w;                   % > 0 if any z_i>0 (true here)
if den <= 0, w = ones(numel(z),1); den = z'*w; end

K = (optimal_economic_cost - sumz) / den;   % scalar ≥ 0
v = 1 + K * w;                               % v_i >= 1
q_rand_ab = 1 - 1 ./ v;                      % in [0,1)
% Verify exact cost match
s = z' * (1./(1 - q_rand_ab));               % should equal optimal_economic_cost

% Save (keep filename for your pipeline)
save_name = '../../Datasets/Massachusetts_county/April/rand_ab_values.mat';
a = NaN; b = NaN;                             % placeholders to match your old outputs
save(save_name, 'q_rand_ab','a','b');

