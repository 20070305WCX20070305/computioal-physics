clear; clc; close all;

%% parameters

xTotal = 1; yTotal = 1; timeTotal = 4.5;

Nx = 80; Ny = 80; Nt = 10000;

colorMin = 0; colorMax = 2.2;

nu = 0.02;

dx = xTotal / (Nx + 1); 
dy = yTotal / (Ny + 1); 
dt = timeTotal / Nt;

%% grid generating

[U, V] = boundary.initialize(Nx, Ny, xTotal, yTotal);

%% solver and plot, real time visualization

x_position = linspace(0, xTotal, Nx+2);
y_position = linspace(0, yTotal, Ny+2);

figure(1);
plot_func = imagesc(x_position, y_position, nan(length(x_position), length(y_position)));
colormap("turbo");
colorbar; 
clim([colorMin, colorMax]);
axis image tight;

time = 0;
solver.visualization(U, V, 1, plot_func, time);

for n = 1:Nt
    % 交错存储，判断旧数据位置，初始时刻为 0，步进 Nt 次
    if mod(n, 2) == 1
        current_index = 1;
        next_index = 2;
    else
        current_index = 2;
        next_index = 1;
    end

    %当前计算端点时间，next 对应
    time = time + dt;

    % 计算next部分边界条件
    [U(:, :, next_index), V(:, :, next_index)] = boundary.boundaryCalculation(Nx, Ny, xTotal, yTotal, time);

    % 求解next矩阵切片 U, V 被更新
    [U, V] = solver.stepForward(U, V, current_index, next_index, dx, dy, dt, nu);

    % 绘图，避免每次都画图，减小开支
    if mod(n, 10) == 0
        solver.visualization(U, V, next_index, plot_func, time);
    end
end