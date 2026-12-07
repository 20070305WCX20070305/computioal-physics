clear, clc, close all;

filePath = "data/results3.mat";

%% 读入文件
data = matfile(filePath);
temp = load(filePath, 'par');
par = temp.par;

%% 中间变量重构与图像参数

xPosition = linspace(0, par.xTotal, par.Nx + 2);
yPosition = linspace(0, par.yTotal, par.Ny + 2);
[X, Y] = ndgrid(xPosition, yPosition);

step = 4;
idx = 1:step:par.Nx+2;
idy = 1:step:par.Ny+2;

figure;
title("二维流体在方腔内的运动");

subplot(1, 2, 1);
plotFunction = imagesc(xPosition, yPosition, zeros(par.Nx + 2, par.Ny + 2));
clim([par.colorMin, par.colorMax]);
colormap("turbo");
colorbar;
axis image tight;


subplot(1, 2, 2);
[lengthX, ~] = size(idx'); [lengthY, ~] = size(idy');
vectorFunction = quiver(X(idx, idy), Y(idx, idy), zeros(lengthX, lengthY), zeros(lengthX, lengthY));
set(vectorFunction, ...
    'AutoScale', 'on', ...
    'AutoScaleFactor', 1, ...
    'LineWidth', 1, ...
    'Color', 'k');

axis equal;
axis tight;

xlabel('x');
ylabel('y');
title('流速场图');

%% 基本信息

% 注意 par 中的网格参数与颜色绘制参数不是必要的，尽量避免使用
% 表现流体流动主要是速度模分布图，但是对于涡旋的可视化，流线图更加清晰

fprintf("数据文件: %s", filePath);
fprintf("网格: %d %d\n时间: %f10.3\n边界速度: %f10.3f\n雷诺数: %f10.3f\n", ...
    par.Nx, par.Ny, par.timeTotal, par.boundaryVelocity, par.Re);

for n = 1:par.Nt
    % 第一张子图
    [A, message] = distribution(data.memoryU(:, :, n), data.memoryV(:, :, n), par.plotMode);
    set(plotFunction, 'CData', A);
    title(sprintf("%s 时间: %.3f / %.3f", message, par.dt * n, par.timeTotal));

    set(vectorFunction, ...
    'UData', data.memoryU(idx, idy, n), ...
    'VData', data.memoryV(idx, idy, n));

    drawnow limitrate;
end


function [A, message] = distribution(U, V, plotMode)
    if plotMode == "U"
        A = U;
        message = "X 方向速度分布";
    elseif plotMode == "V"
        A = V;
        message = "Y 方向速度分布";
    elseif plotMode == "UV"
        A = sqrt(U.^2 + V.^2);
        message = "空间速率分布";
    else
        error("输入模式错误: %s", plotMode);
    end
end