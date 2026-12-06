function par = parameter()
    % 网格构建参数与时间模拟参数
    par.xTotal = 1;
    par.yTotal = 1;
    par.timeTotal = 3; 

    par.Nx = 100;
    par.Ny = 100;
    par.Nt = 1000;

    % Poisson 方程求解
    par.workingPrecision = 1e-5;

    % 实时绘图模式: "close" 不画图， "U" 画x速度热图， "V" 画y速度热图， "UV" 画速率分布图
    par.plotMode = "UV"; % UV 模式将 colorMin 调为0

    par.colorMin = 0;
    par.colorMax = 1.2;
    par.colorMap = "close";

    % 数据存储
    par.saveDataBool = true;

    %% 

    % 流体性质
    par.nu = 0.01;
    par.rho = 1.0;

    % 边界性质
    par.boundaryVelocity = 1;

    %% 

    % 导出量，步进参量
    par.dx = par.xTotal / par.Nx;
    par.dy = par.yTotal / par.Ny;
    par.dt = par.timeTotal / par.Nt;

    % 系统雷诺数
    par.Re = par.boundaryVelocity * par.xTotal / par.nu;
end