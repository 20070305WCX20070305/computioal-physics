clear; clc; close all;

%% parameters and grid

par = parameter();

% 边界条件有效的是中间Nx(Ny)个分量，输出：(Nx+2, Ny+2)
[U, V, Pressure] = grid.gridInitialization(par.Nx, par.Ny, par.boundaryVelocity);

xPosition = linspace(0, par.xTotal, par.Nx + 2);
yPosition = linspace(0, par.yTotal, par.Ny + 2);

%% 数据保存

if ~exist('data', 'dir')
    mkdir('data');
end


fileName = "data/results1.mat";
n = 1;
while (exist(fileName, 'file'))
    fileName = sprintf("data/results%d.mat", n);
    n = n + 1;    
end


save(fileName, 'par', '-v7.3');
file = matfile(fileName, 'Writable', true);
file.memoryU(par.Nx+2, par.Ny+2, par.Nt) = 0;
file.memoryV(par.Nx+2, par.Ny+2, par.Nt) = 0;
file.memoryPressure(par.Nx+2, par.Ny+2, par.Nt) = 0;

%% 主求解器：... -> 压力修正 --> 速度步进 -> ... 

for n = 1:par.Nt
    currentTime = par.dt * n;
    [partialUx, partialUy, partialVx, partialVy] = velocity.autoGradient(U, V, par.dx, par.dy);

    b = poisson.source(partialUx, partialUy, partialVx, partialVy, par.rho);
    Pressure = poisson.poissonSolver(Pressure, b, par.dx, par.dy, par.workingPrecision);

    [U, V] = velocity.stepVelocity(U, V, partialUx, partialUy, partialVx, partialVy, Pressure, par.dx, par.dy, par.dt, par.rho, par.nu);

    file.memoryU(:, :, n) = U;
    file.memoryV(:, :, n) = V;
    file.memoryPressure(:, :, n) = Pressure;
    
    if mod(n, 100) == 0
        disp(n);
    end
end

fprintf("数据已经保存: %s", fileName);