% -------------------------------- information ------------------------------- %
% author:  Chenxuan Wang
% date:    Thursday, December 3, 2026
% code:    2D Burgers 方程的数值解法
%          采用显式有限差分法，但是只能适用于正向流场
% ---------------------------------------------------------------------------- %

clear; clc; close all;

%% parameters 可调部分

xTotal = 1; yTotal = 1; timeTotal = 3;
Nx = 80; Ny = 80; Nt = 10000;
dx = xTotal / (Nx + 1); dy = yTotal / (Ny + 1); dt = timeTotal / (Nt - 1);

nu = 0.01;

%% 计算网格，狄利克雷边界条件

% 对于计算单元 U(1, 1, n)没有实际的意义。

U = zeros(Nx+2, Ny+2, Nt);
V = zeros(Nx+2, Ny+2, Nt);

U = boundaryConditionU(U, Nx, Ny, Nt, xTotal, yTotal, timeTotal);
V = BoundaryConditionV(V, Nx, Ny, Nt, xTotal, yTotal, timeTotal);

%% 迭代求解器

for n = 2:Nt
    uCenter = U(2:end-1, 2:end-1, n-1);
    uleft = U(1:end-2, 2:end-1, n-1);
    uright = U(3:end, 2:end-1, n-1);
    uup = U(2:end-1, 3:end, n-1);
    udown = U(2:end-1, 1:end-2, n-1);

    vCenter = V(2:end-1, 2:end-1, n-1);
    vleft = V(1:end-2, 2:end-1, n-1);
    vright = V(3:end, 2:end-1, n-1);
    vup = V(2:end-1, 3:end, n-1);
    vdown = V(2:end-1, 1:end-2, n-1);

    U(2:end-1, 2:end-1, n) = uCenter - dt*( ...
        uCenter .* (uCenter - uleft) / dx + vCenter .* (uCenter - udown) / dy ...
    ) + nu * dt * ( ...
        (uright - 2*uCenter + uleft) / dx^2 + (uup -2*uCenter + udown) / dy^2 ...
    );

    V(2:end-1, 2:end-1, n) = vCenter - dt*( ...
        uCenter .* (vCenter - vleft) / dx + vCenter .* (vCenter - vdown) / dy ...
    ) + nu * dt * ( ...
        (vright - 2*vCenter + vleft) / dx^2 + (vup -2*vCenter + vdown) / dy^2 ...
    );
end

%% 边界拐角处处理

[U, V] = edgeProcess(U, V);
velocityAbs = sqrt(U.^2 + V.^2);

%% 绘图
x_position = linspace(0, xTotal, Nx+2);
y_position = linspace(0, yTotal, Ny+2);

figure;
func = imagesc(x_position, y_position, velocityAbs(:, :, 1));
colormap("turbo")
colorbar; 
clim([min(velocityAbs(:)), max(velocityAbs(:))]);
axis image tight;

for n = 1:Nt
    set(func, 'CData', velocityAbs(:, :, n));
    title(sprintf('Velocity at time step %d / %d', n, Nt));
    pause(10 / Nt);
end

%% 边界条件函数句柄 可调表达式

function U = boundaryConditionU(U, Nx, Ny, Nt, xTotal, yTotal, timeTotal)
    x = linspace(0, xTotal, Nx+2); 
    y = linspace(0, yTotal, Ny+2); 
    t = linspace(0, timeTotal, Nt);
    [xGrid, tGrid] = ndgrid(x, t);    % 输出 Nx+2 * Nt
    [yGrid, ~] = ndgrid(y, t);        % 输出 Ny+2 * Nt

    % 修改边界条件注意修改函数句柄
    U(1, :, :) = 4.0;

    % 右边界：出流（为了满足狄利克雷条件，给定相同的出流速度）
    U(end, :, :) = 4.0;

    % 上下边界：无滑移壁面
    U(:, 1, :)   = 0;
    U(:, end, :) = 0;
end
   
function V = BoundaryConditionV(V, Nx, Ny, Nt, xTotal, yTotal, timeTotal)
    x = linspace(0, xTotal, Nx+2); 
    y = linspace(0, yTotal, Ny+2); 
    t = linspace(0, timeTotal, Nt);
    [xGrid, tGrid] = ndgrid(x, t);    % 输出 Nx+2 * Nt
    [yGrid, ~] = ndgrid(y, t);        % 输出 Ny+2 * Nt

    % 修改边界条件注意修改函数句柄
    % 左右边界：无垂直速度
    V(1, :, :)   = 0;
    V(end, :, :) = 0;

    % 上边界：固壁
    V(:, end, :) = 0;

    % 下边界：中心脉冲射流
    % 注意：你的脉冲表达式由于 sin 的原因，会在 t=0.3, 0.9, 1.5... 周期性发作
    % 这里加一个平滑启动，防止 t=0 时产生突变
    pulse = exp(-(2 * sin(6 * (t-0.3))).^2);   
    startup = 1 - exp(-t/0.1); % 平滑启动

    % 因为 xGrid 尺寸是 (Nx+2, Nt)，直接赋值即可
    V(:, 1, :) = (9 * exp(-((xGrid-0.5)/0.15).^2)) .* pulse .* startup;
end

function [uNum, vNum] = edgeProcess(uNumOrigin, vNumOrigin)
    uNumOrigin(1,1,:) = NaN; uNumOrigin(1,end,:) = NaN; 
    uNumOrigin(end,1,:) = NaN; uNumOrigin(end,end,:) = NaN;

    vNumOrigin(1,1,:) = NaN; vNumOrigin(1,end,:) = NaN; 
    vNumOrigin(end,1,:) = NaN; vNumOrigin(end,end,:) = NaN;
    uNum = uNumOrigin; vNum = vNumOrigin;
end