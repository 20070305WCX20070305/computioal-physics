% -------------------------------- information ------------------------------- %
% author:  Chenxuan Wang
% date:    Friday, December 4, 2026
% code:    2D Burgers 方程的数值解法
%          采用显式有限差分法，

% 解决问题:      1. 速度为负的时候通过逻辑筛选，自动使用差分方向的调整
%               2. 存储空间巨大，尝试改为边计算边显示，只保存前一个历史状态，交错计算            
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

    [U_gradient_x, ...
    V_gradient_x, ...
    U_gradient_y, ...
    V_gradient_y] = computationGradient(U, V, dx, dy, n-1);

    U(2:end-1, 2:end-1, n) = uCenter - dt*( ...
        uCenter .* U_gradient_x + vCenter .* U_gradient_y ...
    ) + nu * dt * ( ...
        (uright - 2*uCenter + uleft) / dx^2 + (uup -2*uCenter + udown) / dy^2 ...
    );

    V(2:end-1, 2:end-1, n) = vCenter - dt*( ...
        uCenter .* V_gradient_x + vCenter .* V_gradient_y ...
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
colorbar; 
clim([min(velocityAbs(:)), max(velocityAbs(:))]);
axis image tight;

for n = 1:Nt
    set(func, 'CData', velocityAbs(:, :, n));
    title(sprintf('Velocity at time step %d / %d', n, Nt));
    pause(10 / Nt);
end

%% 边界条件函数句柄 可调表达式

% 生成边界条件，可以更改
function U = boundaryConditionU(U, Nx, Ny, Nt, xTotal, yTotal, timeTotal)
    x = linspace(0, xTotal, Nx+2); 
    y = linspace(0, yTotal, Ny+2); 
    t = linspace(0, timeTotal, Nt);
    [xGrid, tGrid] = ndgrid(x, t);    % 输出 Nx+2 * Nt
    [yGrid, ~] = ndgrid(y, t);        % 输出 Ny+2 * Nt

    % 修改边界条件注意修改函数句柄
    U(1, :, :) = 1.0;

    % 右边界：出流（为了满足狄利克雷条件，给定相同的出流速度）
    U(end, :, :) = - 1.0;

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
    V(:, end, :) = 1.0;
    V(:, 1, :) = 0;
end

% 处理边界条件，也就是四个角的数值赋值成 NaN，因为不参与计算
function [uNum, vNum] = edgeProcess(uNumOrigin, vNumOrigin) 
    uNumOrigin(1,1,:) = NaN; uNumOrigin(1,end,:) = NaN; 
    uNumOrigin(end,1,:) = NaN; uNumOrigin(end,end,:) = NaN;

    vNumOrigin(1,1,:) = NaN; vNumOrigin(1,end,:) = NaN; 
    vNumOrigin(end,1,:) = NaN; vNumOrigin(end,end,:) = NaN;
    uNum = uNumOrigin; vNum = vNumOrigin;
end

% 自动正向负向差分
function [U_gradient_x, V_gradient_x, U_gradient_y, V_gradient_y] = computationGradient(U, V, dx, dy, time_index)

    % 生成前向差分结果与后向差分结果
    dudx_positive = (U(2:end-1, 2:end-1, time_index) - U(1:end-2, 2:end-1, time_index)) / dx;
    dudx_nagtive = (U(3:end, 2:end-1, time_index) - U(2:end-1, 2:end-1, time_index)) / dx;

    dudy_positive = (U(2:end-1, 2:end-1, time_index) - U(2:end-1, 1:end-2, time_index)) / dy;
    dudy_nagtive = (U(2:end-1, 3:end, time_index) - U(2:end-1, 2:end-1, time_index)) / dy;

    dvdx_positive = (V(2:end-1, 2:end-1, time_index) - V(1:end-2, 2:end-1, time_index)) / dx;
    dvdx_nagtive = (V(3:end, 2:end-1, time_index) - V(2:end-1, 2:end-1, time_index)) / dx;

    dvdy_positive = (V(2:end-1, 2:end-1, time_index) - V(2:end-1, 1:end-2, time_index)) / dy;
    dvdy_nagtive = (V(2:end-1, 3:end, time_index) - V(2:end-1, 2:end-1, time_index)) / dy;

    % 生成前向差分与后向差分的判断逻辑
    [index1, index2] = size(U(2:end-1, 2:end-1, time_index));
    uBoolPositive = (U(2:end-1, 2:end-1, time_index) >= 0);
    uBoolNagtive = ones(index1, index2) - uBoolPositive;

    vBoolPositive = (V(2:end-1, 2:end-1, time_index) >= 0);
    vBoolNagtive = ones(index1, index2) - vBoolPositive;

    % 线性组合得到自适应的导数

    U_gradient_x = dudx_positive .* uBoolPositive + dudx_nagtive .* uBoolNagtive;
    U_gradient_y = dudy_positive .* vBoolPositive + dudy_nagtive .* vBoolNagtive;
    V_gradient_x = dvdx_positive .* uBoolPositive + dvdx_nagtive .* uBoolNagtive;
    V_gradient_y = dvdy_positive .* vBoolPositive + dvdy_nagtive .* vBoolNagtive;
end