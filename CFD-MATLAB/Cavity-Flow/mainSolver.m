clear; clc; close all;

%% parameters and grid

par = parameter();

% 边界条件有效的是中间Nx(Ny)个分量，输出：(Nx+2, Ny+2)
[U, V, Pressure] = grid.gridInitialization(par.Nx, par.Ny, par.boundaryVelocity);

xPosition = linspace(0, par.xTotal, par.Nx + 2);
yPosition = linspace(0, par.yTotal, par.Ny + 2);

cacheU = repmat(U, 1, 1, par.Nt + 1);
cacheV = repmat(V, 1, 1, par.Nt + 1);

%% 主求解器：... -> 压力修正 --> 速度步进 -> ... 

for n = 1:par.Nt
    currentTime = par.dt * n;
    [partialUx, partialUy, partialVx, partialVy] = velocity.autoGradient(U, V, par.dx, par.dy);

    b = poisson.source(partialUx, partialUy, partialVx, partialVy, par.rho);
    Pressure = poisson.poissonSolver(Pressure, b, par.dx, par.dy, par.workingPrecision);

    [U, V] = velocity.stepVelocity(U, V, partialUx, partialUy, partialVx, partialVy, Pressure, par.dx, par.dy, par.dt, par.rho, par.nu);

    cacheU(:, :, n+1) = U;
    cacheV(:, :, n+1) = V;
end

%% 数据保存

if ~exist('data', 'dir')
    mkdir('data');
end

if par.saveDataBool
    fileName = "data/results.mat";
    n = 1;
    while (exist(fileName, 'file'))
        fileName = sprintf("data/results%d.mat", n);
        n = n + 1;
    end

    save(fileName, "cacheU", "cacheV", "par");
end

fprintf('数据保存成功！');

%% 可视化输出 建议后续独立成组，方便直接运行mat文件

if par.plotMode ~= "close"
    plotFunction = imagesc(xPosition, yPosition, zeros(par.Nx + 2, par.Ny + 2));
    clim([par.colorMin, par.colorMax]);
    colormap(par.colorMap);
    colorbar;
    axis image tight;
end

for n = 1:par.Nt+1
    currentTime = par.dt * n;
    visualization.plotLive(cacheU(:, :, n), cacheV(:, :, n), plotFunction, par.plotMode, currentTime, par.timeTotal);
end