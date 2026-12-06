clear; clc; close all;

%% parameters and grid

par = parameter();

% 边界条件有效的是中间Nx(Ny)个分量，输出：(Nx+2, Ny+2)
[U, V, Pressure] = grid.gridInitialization(par.Nx, par.Ny, par.boundaryVelocity);

xPosition = linspace(0, par.xTotal, par.Nx + 2);
yPosition = linspace(0, par.yTotal, par.Ny + 2);


%% 主求解器：... -> 压力修正 --> 速度步进 -> ... 

if par.plotMode ~= "close"
    plotFunction = imagesc(xPosition, yPosition, zeros(par.Nx + 2, par.Ny + 2));
    clim([par.colorMin, par.colorMax]);
    colormap(par.colorMap);
    colorbar;
    axis image tight;
end

for n = 1:par.Nt
    currentTime = par.dt * n;
    [partialUx, partialUy, partialVx, partialVy] = velocity.autoGradient(U, V, par.dx, par.dy);

    b = poisson.source(partialUx, partialUy, partialVx, partialVy, par.rho);
    poisson.poissonSolver(Pressure, b, par.Nx, par.Ny, par.workingPrecision);

    [U, V] = velocity.stepVelocity(U, V, partialUx, partialUy, partialVx, partialVy, Pressure, par.dx, par.dy, par.dt, par.rho, par.nu);

    if mod(n, 5) == 0
        visualization.plotLive(U, V, plotFunction, par.plotMode, currentTime, par.timeTotal);
    end
end