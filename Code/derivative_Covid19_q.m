function dxdt = derivative_Covid19_q(t, x_prime, A, parameter,q)



[n,~]=size(A);

alpha_transmission = parameter(1);
beta = parameter(2);
epsilon=parameter(3);
r_a=parameter(4);
r_s=parameter(5);
r_q=parameter(6);
s = x_prime(1: n);

q_a = q(1:n);
q_s = q(n+1:2*n);

Q = [zeros(5*n,n), [-alpha_transmission * beta *diag(s) * A ; alpha_transmission * beta * diag(s) * A - (epsilon + r_a)*eye(n) - diag(q_a); epsilon * eye(n); diag(q_a) ; r_a * eye(n)], ...
[-beta  * diag(s)* A; beta * diag(s) * A ; -r_s * eye(n) - diag(q_s)  ; diag(q_s) ; r_s * eye(n)],[zeros(3*n,n); -r_q * eye(n) ; r_q * eye(n)],zeros(5*n,n)];

dxdt= Q * x_prime;


end