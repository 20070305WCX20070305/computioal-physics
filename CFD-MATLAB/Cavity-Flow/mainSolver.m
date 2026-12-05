clear; clc; close all;

%% parameters and grid

par = parameter();

% 边界条件有效的是中间Nx(Ny)个分量，输出：(Nx+2, Ny+2)
[U, V, Pressure] = grid.gridInitialization(Nx, Ny, par.boundaryVelocity);


%% 主求解器：... -> 压力修正 --> 速度步进 -> ... 
for n = 1:Nt
    currentTime = dt * n;
    [partialUx, partialUy, partialVx, partialVy] = velocity.autoGradient(U, V, par.dx, par.dy);

    b = poisson.source(partialUx, partialUy, partialVx, partialVy);
    pressure = poisson.poissonSolver(Pressure, b, par.Nx, par.Ny, par.workingPrecision);

end