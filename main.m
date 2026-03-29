%MAIN Compare full-order RK and fixed-rank RK-BUG on one test problem.
%   This script runs a selected test problem for several time steps and
%   prescribed ranks, computes trajectory errors with respect to a
%   reference solution, and plots the resulting convergence curves.
%
%   Important
%   ---------
%   The time steps must be nested: each coarse time step must be an integer
%   multiple of the reference time step used in TIME_ERROR.

clear;
clc;
close all;

% Test configuration
testcase = 'allen-cahn';
scheme = 'midpoint';
dt_list = [1e-3 5e-3 1e-2 5e-2];
dt_ref = min(dt_list);
rank_list = [10 12 15 20];

% Reference solution computed with a high-order method and a small time step.
[~,X_ref] = rk(testcase,dt_ref,'rkf5');

% Full-order RK errors.
error_rk = zeros(numel(dt_list),1);
for i=1:numel(dt_list)
    [~,X_rk] = rk(testcase,dt_list(i),scheme);
    error_rk(i) = time_error(X_ref,X_rk);
end

% Fixed-rank RK-BUG errors.
error_rk_bug = zeros(numel(dt_list),numel(rank_list));
for j=1:numel(rank_list)
    for i=1:numel(dt_list)
        [~,X_rk_bug] = rk_bug(testcase,dt_list(i),scheme,rank_list(j));
        error_rk_bug(i,j) = time_error(X_ref,X_rk_bug);
    end
end

% Plot results.
figure;
hold on;
for j=1:numel(rank_list)
    loglog(dt_list,error_rk_bug(:,j),'LineWidth',2,'DisplayName',"Rank "+num2str(rank_list(j)));
end
loglog(dt_list,error_rk,':ok','LineWidth',2,'DisplayName','Full rank');
xlim([min(dt_list) max(dt_list)]);
grid on;
grid minor;
set(gca,'FontSize',13);
set(gca,'XScale','log');
set(gca,'YScale','log');
xlabel('$h$','interpreter','latex','FontSize',20);
ylabel('Error','interpreter','latex','FontSize',20);
legend("interpreter","latex","Location","southeast","FontSize",13);
