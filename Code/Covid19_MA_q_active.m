clc
clear all
close all


% load all of the data
prefix = './Datasets/Massachusetts_county/April/';
d = dir([prefix,'*.mat']);
for i=1:length(d)
    load([prefix, d(i).name])
end
% T = tau;
% clear tau
% 
% 
% % generate the data we need
% n = length(home_dwell_county);
% precision = 1e-9;
% home_rate = home_dwell_county/1440;
% tau = diag((1 - home_rate)./sum(T, 2)) * T;
% tau_copy=tau;


N = population;
n = length(N);

k_init = zeros(n,1);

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
r_q = gamma_prime;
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
% generate the best uniform lockdown policy: the uniform lockdown policy
% which has at most economic cost c^*

for q_uni_Covid_19 = 0.001 : 0.001 : 1
    economy_uni = sum ([z_a;z_s] * (1/(1 - q_uni_Covid_19)));
    if economy_uni >= optimal_economic_cost
        q_uni_Covid_19_best = q_uni_Covid_19 * ones(1,2*n);
        economy_cost_Covid_19_uniform = economy_uni;
        break
    end
end
% q_covid_19_uni = q_uni_Covid_19;

%%
q_zeros=zeros(1,2*n);
% M_zeros = [beta_a * diag(s_t0) * A - (epsilon + r_a)*eye(3)- diag(q_zeros(1:3)), beta_s * diag(s_t0) * A;...
%     epsilon*eye(3), -r_s*eye(3) - diag(q_zeros(4:6))];

%%
q_ones=ones(1,2*n);


q_random = q_rand_ab;


%%

alpha = 0.023;
parameter = [alpha_transmission beta epsilon r_a r_s r_q];
tspan = [0 : 0.1 : 1000];

%%
% x_prime_0 = [s_init; x_init; d_init; k_init; h_init];
options = odeset('Events',@myevent);
x_prime_0 = [s_init; x_init; d_init; k_init];
[t1, x_prime_1] = ode45(@(t1, x_prime_1) derivative_Covid19_q(t1, x_prime_1, A, parameter, q_opt), tspan, x_prime_0,options);
[t2, x_prime_2] = ode45(@(t2, x_prime_2) derivative_Covid19_q(t2, x_prime_2, A, parameter, q_uni_Covid_19_best), tspan, x_prime_0,options);
[t3, x_prime_3] = ode45(@(t3, x_prime_3) derivative_Covid19_q(t3, x_prime_3, A, parameter, q_random), tspan, x_prime_0,options);
[t4, x_prime_4] = ode45(@(t4, x_prime_4) derivative_Covid19_q(t4, x_prime_4, A, parameter, q_uni_decline), tspan, x_prime_0,options);
[t5, x_prime_5] = ode45(@(t5, x_prime_5) derivative_Covid19_q(t5, x_prime_5, A, parameter, q_zeros), tspan, x_prime_0,options);
[t6, x_prime_6] = ode45(@(t6, x_prime_6) derivative_Covid19_q(t6, x_prime_6, A, parameter, q_ones), tspan, x_prime_0,options);


x_active_q0 = sum(x_prime_0(n+1 : 3*n) .*[N ; N])*exp(-alpha * tspan);


x_active_q1 = sum(x_prime_1(:, n+1 : 3*n) .* repmat(N',[length(t1), 2]), 2); %active = asymptomatic + symptomatic 


x_active_q2 = sum(x_prime_2(:, n+1 : 3*n) .* repmat(N',[length(t2), 2]), 2);


x_active_q3 = sum(x_prime_3(:, n+1 : 3*n) .* repmat(N',[length(t3), 2]), 2);


x_active_q4 = sum(x_prime_4(:, n+1 : 3*n) .* repmat(N',[length(t4), 2]), 2);


x_active_q5 = sum(x_prime_5(:, n+1 : 3*n) .* repmat(N',[length(t5), 2]), 2);

x_active_q6 = sum(x_prime_6(:, n+1 : 3*n) .* repmat(N',[length(t6), 2]), 2);

figure
loglog(tspan, x_active_q0, 'Linestyle', '-.', 'LineWidth',1.5, 'Color',  [0.49, 0.18, 0.56])
hold on
loglog(t6 , x_active_q6, 'LineWidth',1.5, 'LineWidth',1.5, 'Color',  [0.31 0.31 0.31])
hold on
loglog(t5, x_active_q5,  'LineWidth',1.5, 'Color', [1.0000, 0.6471, 0.0000])
hold on
loglog(t4, x_active_q4,  'LineWidth',1.5, 'Color', [0.0000, 0.0000, 1.0000])
hold on
loglog(t3, x_active_q3,  'LineWidth',1.5, 'Color', [1.0000, 0.5020, 0.8784])
hold on
loglog(t2, x_active_q2,  'LineWidth',1.5, 'Color', [0.0000, 0.5000, 0.0000])
hold on
loglog(t1, x_active_q1,  'LineWidth',1.5, 'Color', [1.0000, 0.0000, 0.0000])
hold on
grid on
legend("$e^{-\alpha t}$", "full quarantine (infinite cost)", "no quarantine ($q = 0$)","uniformly bounded decline (same optimal cost)", ...
    "random quranatine rates (same optimal cost)", "uniform quranatine rates (same optimal cost)",...
    "optimal quranatine rates", 'Interpreter','latex',...
    'FontSize', 10,'FontName', 'Helvetica');
% legend('Interpreter','latex','Location','best');
% ylim([0 7.2]*10^6);
xlim([1, 300])
% Label the axes
xlabel('Time (days)', 'Interpreter', 'latex', 'FontSize', 10, 'FontName', 'Helvetica');
ylabel('Cumulative cases', 'Interpreter', 'latex', 'FontSize', 10, 'FontName', 'Helvetica');

% Set the axes font properties
set(gca, 'FontSize', 10, 'FontName', 'Helvetica');





function dxdt = derivative_Covid19_q(t, x_prime, A, parameter,q)

[n,~]=size(A);

alpha_transmission = parameter(1);
beta = parameter(2);
epsilon=parameter(3);
r_a=parameter(4);
r_s=parameter(5);
r_q=parameter(6);
s = x_prime(1: n);

x_a = x_prime(n+1 : 2*n);
x_s = x_prime(2*n+1 : 3*n);
x_q = x_prime(3*n+1 : 4*n);

% invalid_index = find(x_a <= 0);
% x_a(invalid_index) = 0;
% 
% 
% invalid_index = find(x_s <= 0);
% x_s(invalid_index) = 0;
% 
% invalid_index = find(x_q <= 0);
% x_q(invalid_index) = 0;

x_prime(n+1 : 2*n) = x_a;
x_prime(2*n+1 : 3*n) = x_s;
x_prime(3*n+1 : 4*n) = x_q;


q_a = q(1:n);
q_s = q(n+1:2*n);

% Q = [zeros(5*n,n), [-alpha_transmission * beta *diag(s) * A ; alpha_transmission * beta * diag(s) * A - (epsilon + r_a)*eye(n) - diag(q_a); epsilon * eye(n); diag(q_a) ; r_a * eye(n)], ...
% [-beta  * diag(s)* A; beta * diag(s) * A ; -r_s * eye(n) - diag(q_s)  ; diag(q_s) ; r_s * eye(n)],[zeros(3*n,n); -r_q * eye(n) ; r_q * eye(n)],zeros(5*n,n)];

Q = [zeros(4*n,n), [-alpha_transmission * beta *diag(s) * A ; alpha_transmission * beta * diag(s) * A - (epsilon + r_a)*eye(n) - diag(q_a); epsilon * eye(n); diag(q_a) ], ...
[-beta  * diag(s)* A; beta * diag(s) * A ; -r_s * eye(n) - diag(q_s)  ; diag(q_s)],[zeros(3*n,n); -r_q * eye(n)]];


dxdt= Q * x_prime;


end


function [value,isterminal,direction] = myevent(t, x_prime)
  value = min(x_prime); 
  isterminal = 1;  
  direction = 0;
end
