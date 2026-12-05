function par = parameter()
    % 网格构建参数与时间模拟参数
    par.xTotal = 1;
    par.yTotal = 1;
    par.timeTotal = 3; 

    par.Nx = 80;
    par.Ny = 80;
    par.Nt = 1000;

    % Poisson 方程求解
    par.workingPrecision = 1e-4;

    % 流体性质
    par.nu = 0.01;
    par.rho = 1.0;

    % 边界性质
    par.boundaryVelocity = 1;

    % 导出量，步进参量
    par.dx = par.xTotal / par.Nx;
    par.dy = par.yTotal / par.Ny;
    par.dt = par.timeTotal / par.Nt;

    % 系统雷诺数
    par.Re = par.U_lid * par.xTotal / par.nu;
end