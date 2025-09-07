function [c,ceq] = cost(x)

load("../../Datasets/Massachusetts_county/April/economics_county.mat");

load("../../Datasets/Massachusetts_county/April/optimal_values.mat");

z_a = economics_county ./ max(economics_county); % the cofficient of economy

z_s = z_a;


c = abs(([z_a ; z_s]' * (1./(1-[x(1:14);x(1:14)]))) - optimal_economic_cost) - 1;
ceq = [];