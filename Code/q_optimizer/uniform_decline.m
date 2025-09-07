clc
clear all
close all


% load all of the data
prefix = '../../Datasets/Massachusetts_county/April/';
d = dir([prefix,'*.mat']);
for i=1:length(d)
    load([prefix, d(i).name])
end

z_a = economics_county ./ max(economics_county); % the cofficient of economy

z_s = z_a;


N = population;
n = length(N);


% ====================== PNAS paper =======================================
s_init_all = sum(s_init)/n;
gamma_prime = 0.2;
R_0 = 5.0;
beta_hat = gamma_prime * R_0;
growth_rate_0 = s_init_all * beta_hat - gamma_prime;

% parameter of the model
gamma = gamma_prime;
r_a = gamma_prime;
r_s = gamma_prime;
epsilon = 0.32;
alpha_transmission = 0.6754;


% ====================== Covid-19 =========================================
A = tau * diag(1 ./ sum(diag(N) * tau, 1)) * tau' * diag(N);
times = 0;

beta_upper = 10;
beta_low = 0;
while beta_upper > beta_low + 1e-5
    times = times + 1
    beta = (beta_upper + beta_low) / 2
    M = [alpha_transmission * beta * diag(s_init) * A - (epsilon+r_a)* eye(n), beta * diag(s_init) * A;...
        epsilon * eye(n), -r_s * eye(n)];
    if max(real(eig(M))) - growth_rate_0 > 0
        beta_upper = beta;
    elseif max(real(eig(M)))  - growth_rate_0 < 0
        beta_low = beta;
    else
        break
    end
end


%% 


lambda_max = zeros(n,1);
for i=1:n
    M_sub = [alpha_transmission * beta * s_init(i) * A(i,i) - (epsilon + r_a), beta * s_init(i) * A(i,i);
    epsilon, -r_s];
    lambda_max (i,1) = max(eig(M_sub));
end

% Define the objective function
fun = @(x) x(15);  % Minimize 'alpha'


% Define the inequality constraints (q_i + a >= m_i for i=1 to 14)
A_ineq = [-eye(14),ones(14,1)];
b_ineq = -lambda_max;

% Combine inequality and equality constraints
A = [A_ineq; zeros(1, 15)];
b = [b_ineq; 0];

% Define the bounds for q_i (0 <= q_i <= 1)
lb = [zeros(14, 1); 0.001];
ub = [ones(14, 1); 0.03];

x0 = (lb + ub)/2;

% Define the equality constraint function (|c1_i*(1/(1-q_i)) + c2_i*(1/(1-q_i)) - C| < tol)
nonlcon = @cost;

% Set options for the optimization
options = optimoptions('fmincon','Algorithm','interior-point');

% Solve the optimization problem
[x_opt, fval] = fmincon(fun,x0, A, b, [], [], lb, ub, nonlcon, options);

% Extract the optimal 'a' value
optimal_a = x_opt(15);

% Display the results
disp(['Optimal a: ', num2str(optimal_a)]);

q_uni_decline = [x_opt(1:14);x_opt(1:14)];
cost_uni_decline = [z_a ; z_s]' * (1./(1-q_uni_decline))


alpha_uni_decline = optimal_a;
save_name = ['../../Datasets/Massachusetts_county/April/uni_decline_values', '.mat'];
save(save_name, 'q_uni_decline','cost_uni_decline','alpha_uni_decline');
