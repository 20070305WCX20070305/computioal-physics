clc; clear; close all;

%% 初始参数

xlength = 2; tlength = 2;

Nx = 200; Nt = 2000;
dx = xlength/Nx; dt = tlength/Nt;

v = 0.01;

%% 网格构建

x_position = linspace(0, xlength, Nx+1);
x0 = initialCondition(x_position);
x0 = x0';

tspan = linspace(0, tlength, Nt+1);
tspan = tspan';

[x, t] = ndgrid(x0, tspan);

%% 迭代求解

for n = 2:Nt+1
    x(2:end - 1, n) = x(2:end - 1, n - 1) + v * dt / dx^2 * (x(3:end, n-1) + x(1:end - 2, n-1) - 2 * x(2:end-1, n-1));
    left_boundary = leftBoundaryCondition(tspan(n));
    right_boundary = rightBoundaryCondition(tspan(n));

    x(1, n)   = x(1, n-1)   + v*( x(2, n-1)   - x(1, n-1)   - left_boundary*dx );
    x(end, n) = x(end, n-1) + v*( x(end-1, n-1) - x(end, n-1) + right_boundary*dx );
end

%% 绘图

figure(1);

func = plot(x_position, x(:, 1), 'b-', 'LineWidth', 1.5);
xlim([0, xlength]);
ylim([min(x(:)), max(x(:))]);

for n = 1:Nt+1
    set(func, 'YData', x(:, n));
    title(sprintf('time index: %d / %d', n, Nt+1));
    pause(0.01);
end

%% function 定义

function initialX = initialCondition(x_position)
    initialX = x_position.^2 .* (2 - x_position).^2 .* cos(3 - x_position) + 5;
end

function left_boundary = leftBoundaryCondition(t)
    left_boundary = 1.2 * sin(2 * t);
end

function right_boundary = rightBoundaryCondition(t)
    right_boundary = 2 * t - t^2;
end

