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


% T = tau;
% clear tau

% % generate the data we need
% n = length(home_dwell_county);
% precision = 1e-9;
% home_rate = home_dwell_county/1440;
% tau = diag((1 - home_rate)./sum(T, 2)) * T;
% tau_copy=tau;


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


%% Generating B_0
times = 0;

alpha_upper = 2;
alpha_low = 0;
while alpha_upper > alpha_low + 1e-5
    times = times + 1
    alpha = (alpha_upper + alpha_low) / 2
    B0 = [alpha_transmission * beta * diag(s_init) * A - (epsilon + r_a + 1 - alpha)*eye(n), beta * diag(s_init) * A;
    epsilon*eye(n), -(r_s + 1 - alpha)*eye(n)];
    if max(real(eig(B0))) > 0
        alpha_upper = alpha;
    elseif max(real(eig(B0))) < 0
        alpha_low = alpha;
    else
        break
    end
end

alpha = 0.023;

B0 = [alpha_transmission * beta * diag(s_init) * A - (epsilon + r_a + 1 - alpha)*eye(n), beta * diag(s_init) * A;
    epsilon*eye(n), -(r_s + 1 - alpha)*eye(n)];

z = diag([z_a ; z_s]);

% [T,B] = balance(-z/B0);

% [S,P,B] = balance(-z/B0) 
%% solve for q

d = ones(2*n,1); % initialize d vector

fun = @(d) -ones(1,2*n) / diag(d) * z / B0 * diag(d) * ones(2*n,1); 

% options = optimoptions('fmincon','Algorithm','interior-point');
d_opt = fmincon(fun,d,[],[],[],[],zeros(2*n,1),2*ones(2*n,1));

H = -diag(d_opt) \ z / B0 * diag(d_opt);

sum(H,1)
sum(H,2)

v_opt = -inv(diag(d_opt)) / B0 * diag(d_opt) * ones(2*n,1);
optimal_economic_cost = [z_a ; z_s]' * v_opt;

w_opt = 1./v_opt;
q_a = ones(1,n) - (w_opt(1:n,:))';
q_s = ones(1,n) - (w_opt(n+1:2*n,:))';
q_opt = [q_a,q_s];

figure
plot (1:14,q_a,LineWidth=1.5)
hold on
plot (1:14,q_s,LineWidth=1.5)
grid on
legend ('q^a','q^s');
xlabel('county');
ylabel('rates');

save_name = ['../../Datasets/Massachusetts_county/April/optimal_values', '.mat'];
save(save_name, 'q_opt','optimal_economic_cost','z_a','z_s');




