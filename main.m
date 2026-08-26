%MAIN Compare full-order RK and fixed-rank RK-BUG on one test problem.
%   This script runs a selected matrix differential equation for several
%   time steps and prescribed ranks, computes trajectory errors with
%   respect to a reference solution, and plots the convergence curves.
%
%   The time steps must be nested: each tested time step must be an integer
%   multiple of the reference time step used in TIME_ERROR.

clear;
clc;
close all;

% Test configuration.
testcase  = "allen-cahn";
scheme    = "midpoint";
dt_list   = [1e-3, 5e-3, 1e-2, 5e-2];
rank_list = [10, 12, 15, 20];
dt_ref    = min(dt_list);

% Reference solution computed with a fifth-order method.
[~, X_ref] = rk(testcase, dt_ref, "rkf5");

% Full-order RK errors.
err_rk = zeros(numel(dt_list),1);
for i = 1:numel(dt_list)
    [~, X_rk] = rk(testcase, dt_list(i), scheme);
    err_rk(i) = time_error(X_ref, X_rk);
    clear X_rk;
end

% Fixed-rank RK-BUG errors.
err_rk_bug = zeros(numel(dt_list), numel(rank_list));
for j = 1:numel(rank_list)
    for i = 1:numel(dt_list)
        [~, Y] = rk_bug(testcase, dt_list(i), scheme, rank_list(j));
        err_rk_bug(i,j) = time_error(X_ref, Y);
        clear Y;
    end
end

% Plot the convergence curves.
figure; hold on;
for j = 1:numel(rank_list)
    loglog(dt_list, err_rk_bug(:,j), 'LineWidth', 2, 'DisplayName', sprintf('Rank %d', rank_list(j)));
end
loglog(dt_list, err_rk, ':ok', 'LineWidth', 2, 'DisplayName', 'Full RK');
xlim([min(dt_list), max(dt_list)]);
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 13);
grid on; grid minor;
xlabel('$h$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Error', 'Interpreter', 'latex', 'FontSize', 20);
legend('Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 13);
